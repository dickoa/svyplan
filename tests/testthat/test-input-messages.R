## Messages that name the argument and the correction

frame <- data.frame(stratum = c("A", "B"), N = c(20000, 8000), p = 0.3)

test_that("a wrong choice names its argument", {
  expect_error(
    n_alloc(frame, n = 100, alloc = "equal"),
    "'alloc' must be one of \"optimal\", \"neyman\"",
    fixed = TRUE
  )
  expect_error(n_prop(p = 0.3, moe = 0.05, method = "wald2"), "'method' must")
  expect_error(n_alloc(frame, n = 100, fpc = "psu"), "'fpc' must be one of")
  expect_error(n_alloc(frame, n = 100, alloc = 1), "'alloc' must be one of")
  expect_error(
    n_alloc(frame, n = 100, alloc = c("neyman", "power")),
    "'alloc' must be one of"
  )
})

test_that("choices are matched as by base::match.arg()", {
  reference <- function(x = c("wald", "wilson", "beta")) base::match.arg(x)
  local_version <- function(x = c("wald", "wilson", "beta")) match.arg(x)
  environment(local_version) <- asNamespace("svyplan")
  expect_identical(local_version(), reference())
  expect_identical(local_version(NULL), reference(NULL))
  for (value in c("wald", "wi", "beta", "b")) {
    expect_identical(local_version(value), reference(value))
  }
  expect_error(local_version("w"), "'x' must be one of")
  expect_error(reference("w"))
})

test_that("an argument without a name is reported with an example", {
  expect_error(
    n_prop(0.3, 0.05),
    "1 argument has no name. Give the arguments after 'p' by name, such as moe",
    fixed = TRUE
  )
  expect_error(n_mean(10, 2, 3), "2 arguments have no name")
  expect_error(n_prop(p = 0.3, mo = 0.05, 2), "has no name")
  expect_error(n_prop(p = 0.3, moe = 0.05, def = 2), "'def'")
})

test_that("a missing argument is named", {
  expect_error(prec_prop(0.3), "^'n' is required$")
  expect_error(prec_prop(0.3, plan = svyplan(deff = 2)), "^'n' is required$")
  expect_error(prec_mean(10), "^'n' is required$")
  expect_error(prec_change(p = c(0.3, 0.4)), "^'n' is required$")
  expect_error(prec_pooled(p = 0.3, n = 100), "^'occasions' is required$")
  expect_error(n_pooled(p = 0.3, moe = 0.05), "^'occasions' is required$")
  expect_error(
    n_panel(n_prop(p = 0.3, moe = 0.05)),
    "^'retention' is required$"
  )
  expect_error(power_did(c(0.3, 0.4)), "^'control' is required$")
})

test_that("stratum sizes of the wrong kind are explained", {
  fit <- n_alloc(frame, n = 300)
  expect_error(prec_alloc(frame, n = fit), "first argument of prec_alloc()")
  expect_error(prec_alloc(frame, 600), "so length 2 (it has 1)", fixed = TRUE)
  expect_error(prec_alloc(frame, c(10, NA)), "one finite size per stratum")
  expect_error(prec_alloc(frame, c(10, 0)), "must be positive")
  expect_equal(sum(prec_alloc(fit)$params$achieved$n), 300)
})

test_that("update() on a result says what to call", {
  fits <- list(
    n_prop(p = 0.3, moe = 0.05),
    n_multi(data.frame(p = 0.3, moe = 0.05)),
    prec_prop(0.3, 100),
    n_alloc(frame, n = 100),
    n_cluster(icc = 0.05, p = 0.3, cv = 0.1, stage_cost = c(200, 10)),
    power_prop(p1 = 0.3, p2 = 0.4),
    n_panel(n_prop(p = 0.3, moe = 0.05), 0.9),
    varcomp(deff = 2, take = 10)
  )
  for (fit in fits) {
    expect_error(
      update(fit, deff = 2),
      "applies to a svyplan() profile",
      fixed = TRUE
    )
  }
  expect_equal(update(svyplan(deff = 1), deff = 2)$defaults$deff, 2)
})

test_that("a share without a variance points to the proportion function", {
  expect_error(n_mean(mean = 0.5, moe = 0.02), "use n_prop()", fixed = TRUE)
  expect_error(prec_mean(n = 100, mean = 0.5), "use prec_prop()", fixed = TRUE)
  expect_error(n_mean(mean = 50, moe = 2), "'var' or 'sd'$")
})

test_that("a power result has no SE or cv", {
  skip_if_not_installed("survey")
  fit <- power_prop(p1 = 0.3, p2 = 0.4)
  expect_error(survey::SE(fit), "no standard error")
  expect_error(survey::cv(fit), "no coefficient of variation")
})
