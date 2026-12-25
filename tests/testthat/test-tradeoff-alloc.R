## tradeoff_alloc()

test_that("a trade-off on the education survey prices the local rate", {
  ## Oracle: the first-order rate of the frontier at the continuous worst-
  ## rule optimum, checked against the refit at a multiplier near 1.
  z <- bethel_reference()
  fit <- n_alloc_joint(
    z$frame,
    z$measures,
    objective = rownames(z$d_qh),
    budget = 241,
    objective_rule = "worst",
    fpc = "none"
  )
  res <- tradeoff_alloc(
    fit,
    "Floorspace@.overall",
    "Age@.overall",
    c(0.999, 0.95),
    baseline = "continuous"
  )
  expect_identical(res$continuous_status, c("optimal", "infeasible"))
  expect_identical(res$integer_status[2], "infeasible")
  expect_equal(
    res$estimated_allow_cv[1],
    res$continuous_allow_cv[1],
    tolerance = 2e-4
  )
  comp <- res$components[[1]]
  held <- !is.na(comp$cap_cv)
  expect_true(all(comp$continuous_cv[held] <= comp$cap_cv[held] * (1 + 1e-6)))
  expect_true(all(comp$integer_cv[held] <= comp$cap_cv[held] * (1 + 1e-6)))
  expect_lte(res$integer_cost[1], 241)
  expect_lte(
    res$integer_allow_lower_bound[1],
    res$integer_allow_cv[1] * (1 + 1e-9)
  )
  expect_null(res$n_integer[[2]])
})

test_that("a trade-off's integer solution is the best whole design under the caps", {
  ## Oracle: every whole design of three strata within the budget, with the
  ## other components at their baseline integer CVs and the improved one at
  ## its requested CV.
  frame <- data.frame(
    stratum = letters[1:3],
    N = c(8, 7, 9),
    unit_cost = c(2, 1, 3)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 3),
    name = rep(c("x", "y", "z"), each = 3),
    mean = 1,
    sd = c(1, 2, 2, 3, 1, 1, 2, 1, 3)
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = c("x", "y", "z"),
    budget = 24,
    fpc = "none"
  )
  res <- tradeoff_alloc(fit, "x@.overall", "y@.overall", c(1, 0.97, 0.9))
  states <- as.matrix(expand.grid(lapply(frame$N, seq_len)))
  total <- sum(frame$N)
  cv <- vapply(
    c("x", "y", "z"),
    function(nm) {
      sd <- measures$sd[measures$name == nm]
      sqrt(drop((1 / states) %*% (frame$N * sd)^2)) / total
    },
    numeric(nrow(states))
  )
  base <- fit$objective$.cv
  within <- drop(states %*% frame$unit_cost) <= 24
  for (r in seq_len(nrow(res))) {
    ok <- within &
      cv[, "x"] <= res$requested_cv[r] * (1 + 1e-9) &
      cv[, "z"] <= base[3] * (1 + 1e-9)
    label <- sprintf("cv_mult %g", res$cv_mult[r])
    if (!any(ok)) {
      expect_identical(res$integer_status[r], "infeasible", label = label)
      next
    }
    expect_identical(res$integer_status[r], "optimal", label = label)
    expect_equal(
      res$integer_allow_cv[r],
      min(cv[ok, "y"]),
      tolerance = 1e-10,
      label = label
    )
  }
  ## The original design meets every cap at cv_mult = 1.
  expect_lte(res$integer_allow_cv[1], base[2] * (1 + 1e-12))
})

test_that("a trade-off keeps a continuous result and protects a census", {
  frame <- data.frame(stratum = LETTERS[1:3], region = LETTERS[1:3], N = 30)
  measures <- data.frame(stratum = frame$stratum, name = "y", mean = 1, sd = 1)
  objective <- data.frame(
    name = "y",
    domain = "region",
    level = frame$region,
    component = c("Improve", "Allow", "Protect")
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = objective,
    budget = 10,
    min_n_stratum = c(1, 2, 1),
    fpc = "none"
  )
  res <- tradeoff_alloc(fit, "Improve", "Allow", 0.88, baseline = "continuous")
  expect_identical(res$continuous_status, "optimal")
  expect_identical(res$integer_status, "infeasible")
  expect_lte(res$continuous_improve_cv, res$requested_cv * (1 + 1e-6))
  expect_null(res$n_integer[[1]])

  frame$N[3] <- 3
  frame$take_all <- c(FALSE, FALSE, TRUE)
  fit <- n_alloc_joint(frame, measures, objective = objective, budget = 13)
  res <- tradeoff_alloc(fit, "Improve", "Allow", 0.99)
  expect_identical(res$integer_status, "optimal")
  expect_identical(res$components[[1]]$integer_cv[3], 0)
  expect_equal(unname(res$n_integer[[1]][3]), 3)
})

test_that("a trade-off keeps the fit's floors and targets", {
  frame <- data.frame(
    stratum = letters[1:4],
    N = c(400, 300, 500, 200),
    region = c("N", "N", "S", "S"),
    unit_cost = c(2, 1, 3, 1)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("y", "z"), each = 4),
    mean = 1,
    sd = c(1, 2, 2, 3, 1, 1, 2, 1)
  )
  floor <- data.frame(domain = "region", level = "S", min_n = 150)
  targets <- data.frame(name = "y", domain = "region", level = "N", cv = 0.12)
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = targets,
    objective = c("y", "z"),
    budget = 900,
    fpc = "none",
    min_n_domain = floor
  )
  res <- tradeoff_alloc(fit, "z@.overall", "y@.overall", 0.98)
  expect_identical(res$integer_status, "optimal")
  n <- res$n_integer[[1]]
  expect_gte(sum(n[3:4]), 150)
  assessed <- prec_alloc_joint(fit, n = unname(n))
  expect_true(all(assessed$detail$.pass))
  expect_true(all(assessed$domain_floors$.pass))
  expect_lte(sum(n * frame$unit_cost), 900)
})

test_that("inputs that tradeoff_alloc() cannot compare are an error", {
  z <- bethel_reference()
  fit <- n_alloc_joint(
    z$frame,
    z$measures,
    objective = rownames(z$d_qh),
    budget = 241,
    fpc = "none"
  )
  cost <- n_alloc_joint(
    z$frame,
    z$measures,
    targets = data.frame(name = "Age", cv = 0.08),
    fpc = "none"
  )
  expect_error(
    tradeoff_alloc(cost, "Age@.overall", "Oil@.overall"),
    "budget fit"
  )
  expect_error(
    tradeoff_alloc(fit, "Age@.overall", "Age@.overall"),
    "two different components"
  )
  expect_error(
    tradeoff_alloc(fit, "Age@.overall", "Missing"),
    "two different components"
  )
  expect_error(
    tradeoff_alloc(fit, "Age@.overall", "Oil@.overall", 1.1),
    "at most 1"
  )
  for (bad in list("int", c("integer", "continuous"), NA_character_, 1)) {
    expect_error(
      tradeoff_alloc(fit, "Age@.overall", "Oil@.overall", baseline = bad),
      "'baseline' must be \"integer\" or \"continuous\"",
      fixed = TRUE
    )
  }
  expect_identical(
    tradeoff_alloc(
      fit,
      "Age@.overall",
      "Oil@.overall",
      baseline = c(b = "continuous")
    ),
    tradeoff_alloc(fit, "Age@.overall", "Oil@.overall", baseline = "continuous")
  )
})

test_that("a trade-off keeps a census that the budget paid for", {
  ## C is not take-all, but the fit takes all 3 of its units, so its CV is
  ## 0 and must stay 0.
  frame <- data.frame(
    stratum = LETTERS[1:3],
    region = LETTERS[1:3],
    N = c(30, 30, 3)
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "y",
    mean = 1,
    sd = c(1, 1, 5)
  )
  objective <- data.frame(
    name = "y",
    domain = "region",
    level = frame$region,
    component = c("Improve", "Allow", "Protect")
  )
  fit <- n_alloc_joint(frame, measures, objective = objective, budget = 15)
  expect_identical(as.numeric(fit$detail$.n[3]), 3)
  res <- tradeoff_alloc(fit, "Improve", "Allow", 0.95)
  expect_identical(res$integer_status, "optimal")
  expect_identical(res$components[[1]]$integer_cv[3], 0)
})

test_that("a trade-off tightens a target that the fit has on the same estimate", {
  frame <- data.frame(
    stratum = letters[1:3],
    N = c(8, 7, 9),
    unit_cost = c(2, 1, 3)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("x", "y"), each = 3),
    mean = 1,
    sd = c(1, 2, 2, 3, 1, 1)
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = data.frame(name = "x", cv = 0.5),
    objective = c("x", "y"),
    budget = 40,
    fpc = "none"
  )
  res <- tradeoff_alloc(fit, "x@.overall", "y@.overall", 0.97)
  expect_identical(res$integer_status, "optimal")
  expect_lte(res$integer_improve_cv, res$requested_cv * (1 + 1e-9))
})

test_that("the trade-off estimate counts a binding target on improve", {
  skip_on_cran()
  ## Oracle: the refit at cv_mult = 0.9999, a first-order exchange.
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
  fold <- function(fit) {
    y <- tradeoff_alloc(
      fit,
      "a@.overall",
      "b@.overall",
      cv_mult = 0.9999,
      baseline = "continuous"
    )
    (y$continuous_allow_cv - y$baseline_allow_cv) /
      (y$estimated_allow_cv - y$baseline_allow_cv)
  }
  seen <- 0L
  for (rule in c("sum", "worst")) {
    for (target in c(0.285, 0.275, 0.27, 0.26)) {
      fit <- n_alloc_joint(
        frame,
        measures,
        objective = c("a", "b"),
        budget = 80,
        objective_rule = rule,
        targets = data.frame(name = "a", cv = target)
      )
      if (!fit$continuous$constraints$.binding) {
        next
      }
      expect_equal(fold(fit), 1, tolerance = 0.01, label = paste(rule, target))
      seen <- seen + 1L
    }
  }
  expect_identical(seen, 5L)
  heavy <- n_alloc_joint(
    frame,
    measures,
    budget = 80,
    objective_rule = "worst",
    objective = data.frame(name = c("a", "b"), priority = c(1, 2)),
    targets = data.frame(name = "a", cv = 0.26)
  )
  expect_true(heavy$continuous$constraints$.binding)
  expect_equal(fold(heavy), 1, tolerance = 0.01)
  free <- n_alloc_joint(frame, measures, objective = c("a", "b"), budget = 80)
  y <- tradeoff_alloc(
    free,
    "a@.overall",
    "b@.overall",
    cv_mult = 0.98,
    baseline = "continuous"
  )
  cv <- free$continuous$objective$.cv
  expect_equal(
    y$estimated_allow_cv,
    sqrt(cv[2]^2 + cv[1]^2 - (0.98 * cv[1])^2),
    tolerance = 1e-12
  )
  allow <- n_alloc_joint(
    frame,
    measures,
    budget = 80,
    objective = data.frame(name = c("a", "b"), priority = c(1, 0.01)),
    targets = data.frame(name = "b", cv = 0.25)
  )
  expect_true(allow$continuous$constraints$.binding)
  expect_true(is.na(
    tradeoff_alloc(
      allow,
      "a@.overall",
      "b@.overall",
      baseline = "continuous"
    )$estimated_allow_cv
  ))
})

test_that("a target named like a trade-off cap keeps both rows", {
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
  run <- function(id) {
    fit <- n_alloc_joint(
      frame,
      measures,
      objective = c("a", "b"),
      budget = 80,
      targets = data.frame(name = "a", moe = 0.8, constraint = id)
    )
    tradeoff_alloc(fit, "a@.overall", "b@.overall", 0.98)[
      c("continuous_status", "integer_status", "integer_allow_cv")
    ]
  }
  expect_identical(run(".tradeoff:a@.overall"), run("a"))
})

test_that("a binding target on a proportional estimate counts regardless of its label", {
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
  a <- measures[measures$name == "a", ]
  for (copy in list(
    list(sd = 1, mean = 1, cv = 0.27),
    list(sd = 2, mean = 1, cv = 0.54),
    list(sd = 1, mean = 2, cv = 0.135)
  )) {
    third <- transform(
      a,
      name = "third",
      sd = sd * copy$sd,
      mean = mean * copy$mean
    )
    fit <- n_alloc_joint(
      frame,
      rbind(measures, third),
      objective = c("a", "b"),
      budget = 80,
      targets = data.frame(name = "third", cv = copy$cv)
    )
    expect_true(fit$continuous$constraints$.binding)
    y <- tradeoff_alloc(
      fit,
      "a@.overall",
      "b@.overall",
      cv_mult = 0.9999,
      baseline = "continuous"
    )
    expect_equal(
      (y$continuous_allow_cv - y$baseline_allow_cv) /
        (y$estimated_allow_cv - y$baseline_allow_cv),
      1,
      tolerance = 0.01,
      label = paste(unlist(copy), collapse = " ")
    )
  }
})

test_that("a binding target on a combination of components counts each part", {
  ## Oracle: the refit at cv_mult = 0.9999. The combination once counted for
  ## nothing, an estimate 2.35 times too small.
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(30, 40, 50),
    unit_cost = c(1, 1, 2)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 3),
    name = rep(c("a", "b", "c"), each = 3),
    mean = 1,
    sd = c(1, 2, 4, 4, 2, 1, 2, 2, 2)
  )
  sd_of <- function(x) measures$sd[measures$name == x]
  combine <- function(w, cv, objective) {
    comp <- data.frame(
      stratum = frame$stratum,
      name = "comp",
      mean = 1,
      sd = sqrt(sd_of("a")^2 + w * sd_of(names(w))^2)
    )
    fit <- n_alloc_joint(
      frame,
      rbind(measures, comp),
      objective = objective,
      budget = 80,
      targets = data.frame(name = "comp", cv = cv)
    )
    expect_true(fit$continuous$constraints$.binding)
    fit
  }
  run <- function(fit, improve, allow) {
    tradeoff_alloc(
      fit,
      paste0(improve, "@.overall"),
      paste0(allow, "@.overall"),
      cv_mult = 0.9999,
      baseline = "continuous"
    )
  }
  fold <- function(y) {
    (y$continuous_allow_cv - y$baseline_allow_cv) /
      (y$estimated_allow_cv - y$baseline_allow_cv)
  }
  two <- combine(c(b = 0.05), 0.28, c("a", "b"))
  expect_equal(fold(run(two, "a", "b")), 1, tolerance = 0.01)
  back <- run(two, "b", "a")
  expect_true(is.na(back$estimated_allow_cv))
  expect_identical(back$continuous_status, "infeasible")
  three <- combine(c(c = 0.5), 0.32, c("a", "b", "c"))
  expect_equal(fold(run(three, "a", "b")), 1, tolerance = 0.01)
  expect_equal(fold(run(three, "c", "b")), 1, tolerance = 0.01)
  expect_true(is.na(run(three, "b", "a")$estimated_allow_cv))
})

test_that("a moe target on a zero-mean estimate gives its cv twin's slope", {
  ## Oracle: the same constraint stated as a cv on an estimate with the same
  ## variance. The zero total once made the estimate NA.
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
  balance <- transform(
    measures[measures$name == "a", ],
    name = "balance",
    mean = c(-1, 2, -1)
  )
  est <- function(targets) {
    fit <- n_alloc_joint(
      frame,
      rbind(measures, balance),
      objective = c("a", "b"),
      budget = 80,
      targets = targets
    )
    expect_true(fit$continuous$constraints$.binding)
    tradeoff_alloc(
      fit,
      "a@.overall",
      "b@.overall",
      cv_mult = 0.9999,
      baseline = "continuous"
    )$estimated_allow_cv
  }
  twin <- est(data.frame(name = "a", cv = 0.27))
  expect_true(is.finite(twin))
  expect_equal(
    est(data.frame(name = "balance", moe = 0.27 * qnorm(0.975))),
    twin,
    tolerance = 1e-8
  )
})

test_that("components with dependent variances give no trade-off estimate", {
  ## Oracle: the refit, 3.2 times the estimate when the overall component
  ## and those of all its domains share one objective.
  frame <- data.frame(
    stratum = c("A", "B", "C", "D"),
    N = c(400, 300, 200, 100),
    unit_cost = c(1, 2, 3, 1),
    region = c("n", "n", "s", "s")
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("inc", "cov"), each = 4),
    mean = c(50, 60, 70, 40, rep(NA, 4)),
    sd = c(20, 25, 40, 10, rep(NA, 4)),
    p = c(rep(NA, 4), 0.3, 0.5, 0.2, 0.4)
  )
  objective <- data.frame(
    name = c("inc", "inc", "inc", "cov"),
    domain = c(".overall", "region", "region", ".overall"),
    level = c(NA, "n", "s", NA)
  )
  fit <- n_alloc_joint(frame, measures, objective = objective, budget = 300)
  y <- tradeoff_alloc(
    fit,
    "inc@.overall",
    "cov@.overall",
    cv_mult = 0.9999,
    baseline = "continuous"
  )
  expect_identical(y$continuous_status, "optimal")
  expect_true(is.na(y$estimated_allow_cv))
  single <- n_alloc_joint(
    frame,
    measures,
    objective = c("inc", "cov"),
    budget = 300
  )
  expect_true(is.finite(
    tradeoff_alloc(
      single,
      "inc@.overall",
      "cov@.overall",
      cv_mult = 0.9999,
      baseline = "continuous"
    )$estimated_allow_cv
  ))
})

test_that("with a stratum at its bound, a combined target stays in the span", {
  ## Oracle: the refit at cv_mult = 0.9999. The bound stratum's coefficients
  ## once put the target outside the span, an estimate 2.35 times too small.
  frame <- data.frame(
    stratum = c("a", "b", "c", "d"),
    N = c(30, 40, 50, 10),
    unit_cost = c(1, 1, 2, 5)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 3),
    name = rep(c("a", "b", "composite"), each = 4),
    mean = rep(c(1, 1, 1, 0), 3),
    sd = c(
      1,
      2,
      4,
      0,
      4,
      2,
      1,
      0,
      sqrt(c(1, 2, 4)^2 + 0.05 * c(4, 2, 1)^2),
      0.2
    )
  )
  cap <- sqrt(0.28^2 + 10^2 * 0.2^2 * (1 - 1 / 10) / 120^2)
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = c("a", "b"),
    budget = 85,
    targets = data.frame(name = "composite", cv = cap)
  )
  expect_true(fit$continuous$constraints$.binding)
  expect_identical(fit$continuous$detail$.binding, c(FALSE, FALSE, FALSE, TRUE))
  y <- tradeoff_alloc(
    fit,
    "a@.overall",
    "b@.overall",
    cv_mult = 0.9999,
    baseline = "continuous"
  )
  expect_equal(
    (y$continuous_allow_cv - y$baseline_allow_cv) /
      (y$estimated_allow_cv - y$baseline_allow_cv),
    1,
    tolerance = 0.01
  )
})

test_that("with a floor kept at its level, a combined target stays in the span", {
  ## Oracle: the refit at cv_mult = 0.9999. Moves that broke the floor once
  ## put the target outside the span, an estimate 2.35 times too small.
  frame <- data.frame(
    stratum = letters[1:5],
    N = c(30, 40, 50, 10, 10),
    unit_cost = c(1, 1, 2, 5, 5),
    region = c("core", "core", "core", "out", "out")
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 3),
    name = rep(c("a", "b", "composite"), each = 5),
    mean = rep(c(1, 1, 1, 0, 0), 3),
    sd = c(
      1,
      2,
      4,
      0,
      0,
      4,
      2,
      1,
      0,
      0,
      sqrt(c(1, 2, 4)^2 + 0.05 * c(4, 2, 1)^2),
      0.2,
      0.2
    )
  )
  cap <- sqrt(0.28^2 + 2 * 4 * (1 / 2 - 1 / 10) / 120^2)
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = c("a", "b"),
    budget = 100,
    targets = data.frame(name = "composite", cv = cap),
    min_n_domain = data.frame(domain = "region", level = "out", min_n = 4)
  )
  expect_true(fit$continuous$constraints$.binding)
  expect_false(any(fit$continuous$detail$.binding))
  expect_equal(fit$continuous$domain_floors$.achieved, 4)
  y <- tradeoff_alloc(
    fit,
    "a@.overall",
    "b@.overall",
    cv_mult = 0.9999,
    baseline = "continuous"
  )
  expect_equal(
    (y$continuous_allow_cv - y$baseline_allow_cv) /
      (y$estimated_allow_cv - y$baseline_allow_cv),
    1,
    tolerance = 0.01
  )
})

test_that("a component that a binding floor keeps constant still gives no estimate", {
  skip_on_cran()
  ## Oracle: closed form. With `out` at its floor of 5 and its strata at
  ## their Neyman counts 2 and 3, the cheapest total for a regional CV of w
  ## is 6.25 / (w^2 + 0.325), and the two core strata share what is left.
  ## The projected coefficients of `out` are roundoff, which once passed for
  ## a full rank and gave an estimate whose move was 6.4 times too small.
  frame <- data.frame(
    stratum = c("a", "b", "d", "e"),
    N = c(100, 100, 10, 10),
    unit_cost = c(1, 1, 10, 10),
    region = c("core", "core", "out", "out")
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "y",
    mean = 1,
    sd = c(20, 20, 2, 3)
  )
  objective <- data.frame(
    name = "y",
    domain = "region",
    level = c("out", "core")
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = objective,
    budget = 100,
    min_n_domain = data.frame(domain = "region", level = "out", min_n = 5)
  )
  expect_identical(fit$optimization$slopes, "available")
  expect_false(any(fit$continuous$detail$.binding))
  expect_equal(fit$continuous$detail$.n, c(25, 25, 2, 3), tolerance = 1e-8)
  y <- tradeoff_alloc(
    fit,
    "y@region=out",
    "y@region=core",
    cv_mult = 0.99999,
    baseline = "continuous"
  )
  expect_true(is.na(y$estimated_allow_cv))
  out_n <- 6.25 / (y$requested_cv^2 + 0.325)
  expect_equal(
    y$continuous_allow_cv,
    sqrt(200 / ((100 - 10 * out_n) / 2) - 2),
    tolerance = 1e-7
  )
  back <- tradeoff_alloc(
    fit,
    "y@region=core",
    "y@region=out",
    cv_mult = 0.99999,
    baseline = "continuous"
  )
  expect_true(is.na(back$estimated_allow_cv))
  expect_identical(back$continuous_status, "infeasible")
})

test_that("with a constant component, the estimate between two others remains", {
  skip_on_cran()
  ## Oracle: the refit at cv_mult = 0.9999. `out` sits at its floor in its
  ## Neyman counts under both rules, and c1 and c2 trade around it.
  frame <- data.frame(
    stratum = c("a", "b", "c", "g", "d", "e"),
    N = c(100, 100, 80, 120, 10, 10),
    unit_cost = c(1, 1, 2, 1, 10, 10),
    region = c("c1", "c1", "c2", "c2", "out", "out")
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "y",
    mean = 1,
    sd = c(20, 15, 12, 25, 2, 3)
  )
  objective <- data.frame(
    name = "y",
    domain = "region",
    level = c("out", "c1", "c2")
  )
  seen <- character(0)
  for (rule in c("sum", "worst")) {
    fit <- n_alloc_joint(
      frame,
      measures,
      objective = objective,
      budget = 160,
      min_n_domain = data.frame(domain = "region", level = "out", min_n = 5),
      objective_rule = rule
    )
    expect_identical(fit$optimization$slopes, "available")
    expect_equal(fit$continuous$detail$.n[5:6], c(2, 3), tolerance = 1e-8)
    ids <- fit$continuous$objective$component
    for (pair in list(c(2, 3), c(3, 2), c(1, 2), c(1, 3), c(2, 1), c(3, 1))) {
      y <- tradeoff_alloc(
        fit,
        ids[pair[1]],
        ids[pair[2]],
        cv_mult = 0.9999,
        baseline = "continuous"
      )
      if (1 %in% pair) {
        expect_true(is.na(y$estimated_allow_cv))
      } else {
        expect_equal(
          (y$continuous_allow_cv - y$baseline_allow_cv) /
            (y$estimated_allow_cv - y$baseline_allow_cv),
          1,
          tolerance = 0.01
        )
      }
      seen <- c(seen, paste(rule, pair[1], pair[2]))
    }
  }
  expect_setequal(
    seen,
    paste(
      rep(c("sum", "worst"), each = 6),
      c("2 3", "3 2", "1 2", "1 3", "2 1", "3 1")
    )
  )
})

test_that("a binding target on a third component keeps the estimate", {
  ## Oracle: the refit at cv_mult = 0.99999. The target on w weighs on
  ## neither y nor z, and its two weights are roundoff beside the third.
  ## Judged against each other, they once read as a broken target.
  frame <- data.frame(
    stratum = letters[1:5],
    N = c(260, 156, 71, 272, 204),
    unit_cost = c(2.5, 2.5, 1.9, 3.2, 3.4)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 3),
    name = rep(c("y", "z", "w"), each = 5),
    mean = 1,
    sd = c(
      2.6,
      1.73,
      1.25,
      2.08,
      0.88,
      2.99,
      2.47,
      2.88,
      2.23,
      0.59,
      0.87,
      1.84,
      2.62,
      2.56,
      0.97
    )
  )
  free <- n_alloc_joint(frame, measures, objective = c("y", "z"), budget = 150)
  w_cv <- sqrt(sum(
    (frame$N * measures$sd[11:15])^2 *
      (1 / free$continuous$detail$.n - 1 / frame$N)
  )) /
    sum(frame$N)
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = c("y", "z", "w"),
    budget = 150,
    targets = data.frame(name = "w", cv = 0.9 * w_cv)
  )
  expect_true(fit$continuous$constraints$.binding)
  expect_false(any(fit$continuous$detail$.binding))
  expect_identical(fit$optimization$slopes, "available")
  weight <- svyplan:::.tradeoff_target_terms(fit, 1:2)[[1L]]$weight
  expect_lt(max(abs(weight[1:2])), 1e-10 * weight[3])
  y <- tradeoff_alloc(
    fit,
    "y@.overall",
    "z@.overall",
    cv_mult = 0.99999,
    baseline = "continuous"
  )
  expect_equal(
    (y$continuous_allow_cv - y$baseline_allow_cv) /
      (y$estimated_allow_cv - y$baseline_allow_cv),
    1,
    tolerance = 0.02
  )
  ## The same fit with the third component in a unit of 1e-157.
  scaled <- measures
  third <- scaled$name == "w"
  scaled$mean[third] <- 1e-157 * scaled$mean[third]
  scaled$sd[third] <- 1e-157 * scaled$sd[third]
  tiny <- n_alloc_joint(
    frame,
    scaled,
    objective = c("y", "z", "w"),
    budget = 150,
    targets = data.frame(name = "w", cv = 0.9 * w_cv)
  )
  expect_true(tiny$continuous$constraints$.binding)
  refit <- tradeoff_alloc(
    tiny,
    "y@.overall",
    "z@.overall",
    cv_mult = 0.99999,
    baseline = "continuous"
  )
  expect_identical(refit$continuous_status, "optimal")
  expect_equal(refit$estimated_allow_cv, y$estimated_allow_cv, tolerance = 1e-8)
  expect_equal(
    refit$continuous_allow_cv,
    y$continuous_allow_cv,
    tolerance = 1e-8
  )
})

test_that("a component with every stratum at a bound keeps the estimate of the others", {
  ## Oracle: the refit at cv_mult = 0.99999. The strata of `out` are taken
  ## whole, so its coefficients off the bounds are exactly zero.
  frame <- data.frame(
    stratum = c("a", "b", "c", "g", "d", "e"),
    N = c(100, 100, 80, 120, 2, 3),
    unit_cost = c(1, 1, 2, 1, 10, 10),
    region = c("c1", "c1", "c2", "c2", "out", "out"),
    take_all = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE)
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "y",
    mean = 1,
    sd = c(20, 15, 12, 25, 2, 3)
  )
  objective <- data.frame(
    name = "y",
    domain = "region",
    level = c("out", "c1", "c2")
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = objective,
    budget = 160,
    fpc = "none"
  )
  expect_identical(fit$optimization$slopes, "available")
  expect_identical(fit$continuous$detail$.binding, rep(c(FALSE, TRUE), c(4, 2)))
  expect_identical(max(.joint_problem(fit)$objective$A[1:4, 1]), 0)
  ids <- fit$continuous$objective$component
  seen <- character(0)
  for (pair in list(c(2, 3), c(3, 2), c(1, 2), c(2, 1))) {
    y <- tradeoff_alloc(
      fit,
      ids[pair[1]],
      ids[pair[2]],
      cv_mult = 0.99999,
      baseline = "continuous"
    )
    if (1 %in% pair) {
      expect_true(is.na(y$estimated_allow_cv))
    } else {
      expect_equal(
        (y$continuous_allow_cv - y$baseline_allow_cv) /
          (y$estimated_allow_cv - y$baseline_allow_cv),
        1,
        tolerance = 0.01
      )
    }
    seen <- c(seen, paste(pair, collapse = " "))
  }
  expect_setequal(seen, c("2 3", "3 2", "1 2", "2 1"))
})

test_that("a component whose strata are all take-all takes no cap in the refit", {
  ## Oracle: the first-order estimate, as above. The draws below perturb the
  ## standard deviations and the budget at roundoff size. With a cap on `out`
  ## at its own CV, these left the solver a flat dual at the lower end of
  ## the objective bracket and the refit unknown.
  frame <- data.frame(
    stratum = c("a", "b", "c", "g", "d", "e"),
    N = c(100, 100, 80, 120, 2, 3),
    unit_cost = c(1, 1, 2, 1, 10, 10),
    region = c("c1", "c1", "c2", "c2", "out", "out"),
    take_all = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE)
  )
  objective <- data.frame(
    name = "y",
    domain = "region",
    level = c("out", "c1", "c2")
  )
  set.seed(1)
  draws <- lapply(1:54, function(r) {
    e <- 10^runif(1, -15, -12)
    list(sd = 1 + e * rnorm(6), budget = 1 + e * rnorm(1))
  })
  for (r in c(1, 5, 14, 24, 54)) {
    measures <- data.frame(
      stratum = frame$stratum,
      name = "y",
      mean = 1,
      sd = c(20, 15, 12, 25, 2, 3) * draws[[r]]$sd
    )
    fit <- n_alloc_joint(
      frame,
      measures,
      objective = objective,
      budget = 160 * draws[[r]]$budget,
      fpc = "none"
    )
    ids <- fit$continuous$objective$component
    y <- tradeoff_alloc(
      fit,
      ids[2],
      ids[3],
      cv_mult = 0.99999,
      baseline = "continuous"
    )
    expect_identical(y$continuous_status, "optimal", label = r)
    expect_equal(
      (y$continuous_allow_cv - y$baseline_allow_cv) /
        (y$estimated_allow_cv - y$baseline_allow_cv),
      1,
      tolerance = 0.01,
      label = r
    )
  }
})

test_that("a take-all component cannot be the one improved", {
  frame <- data.frame(
    stratum = c("a", "b", "d", "e"),
    N = c(100, 100, 2, 3),
    unit_cost = c(1, 1, 10, 10),
    region = c("c1", "c1", "out", "out"),
    take_all = c(FALSE, FALSE, TRUE, TRUE)
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "y",
    mean = 1,
    sd = c(20, 15, 2, 3)
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = data.frame(
      name = "y",
      domain = "region",
      level = c("out", "c1")
    ),
    budget = 120,
    fpc = "none"
  )
  ids <- fit$continuous$objective$component
  y <- tradeoff_alloc(
    fit,
    ids[1],
    ids[2],
    cv_mult = 0.9,
    baseline = "continuous"
  )
  expect_identical(y$continuous_status, "infeasible")
  expect_true(is.na(y$continuous_allow_cv))
})

test_that("the trade-off estimate does not depend on a measure's unit", {
  ## A CV is free of the unit, so the estimate at a unit of 1e76 is the
  ## estimate at 1. The squares of the variance coefficients overflow there.
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(30, 40, 50),
    unit_cost = c(1, 1, 2)
  )
  estimate <- vapply(
    c(1, 1e76),
    function(k) {
      measures <- data.frame(
        stratum = rep(frame$stratum, 2),
        name = rep(c("a", "b"), each = 3),
        mean = rep(c(k, 1), each = 3),
        sd = c(k * c(1, 2, 4), 4, 2, 1)
      )
      fit <- n_alloc_joint(
        frame,
        measures,
        objective = c("a", "b"),
        budget = 80
      )
      tradeoff_alloc(
        fit,
        "a@.overall",
        "b@.overall",
        cv_mult = 0.9999,
        baseline = "continuous"
      )$estimated_allow_cv
    },
    numeric(1)
  )
  expect_true(all(is.finite(estimate)))
  expect_equal(estimate[2], estimate[1], tolerance = 1e-8)
})

## Infeasible plans by class

## The tradeoff sorted a refusal into infeasible or unknown by phrases of its
## message, which input refusals share. The proven infeasibility refusals of
## the joint allocator now carry svyplan_error_alloc_infeasible.
test_that("the joint allocator classes its infeasibility errors", {
  frame <- data.frame(stratum = c("a", "b"), N = c(100, 200), unit_cost = 1:2)
  measures <- data.frame(
    stratum = c("a", "b"),
    name = "y",
    mean = 10,
    sd = c(5, 8)
  )
  infeasible <- "svyplan_error_alloc_infeasible"
  expect_error(
    n_alloc_joint(
      frame,
      measures,
      targets = data.frame(name = "y", cv = 0.01),
      objective = "y",
      budget = 50
    ),
    "'budget' cannot fund",
    class = infeasible
  )
  expect_error(
    n_alloc_joint(
      frame,
      measures,
      objective = "y",
      budget = 500,
      min_n_stratum = c(150, 40)
    ),
    "lower bounds exceed stratum population",
    class = infeasible
  )
  refused <- tryCatch(
    n_alloc_joint(frame, measures[0, ], objective = "y", budget = 500),
    error = identity
  )
  expect_false(inherits(refused, infeasible))
})
