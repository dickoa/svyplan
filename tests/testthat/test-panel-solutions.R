## The two solutions of a panel result

test_that("a fixed panel stores the plan at its whole recruitment", {
  plan <- n_panel(n_prop(p = 0.3, moe = 0.03), retention = c(0.9, 0.9))
  int <- plan
  whole <- ceiling(plan$continuous$n_issued)
  expect_identical(int$n_issued, whole)
  expect_identical(as.integer(plan), as.integer(whole))
  ## Rung 1: respondents and the Wald standard error at each wave
  resp <- whole * c(1, 0.9, 0.81)
  expect_equal(int$waves$n_resp, resp, tolerance = 1e-12)
  expect_equal(int$waves$se, sqrt(0.3 * 0.7 / resp), tolerance = 1e-12)
  expect_equal(int$n_resp, resp[[3L]], tolerance = 1e-12)
  expect_equal(int$se, sqrt(0.3 * 0.7 / resp[[3L]]), tolerance = 1e-12)
  expect_lt(int$moe, plan$continuous$moe)
})

test_that("a rotating panel stores whole entrants and the units they hold", {
  plan <- n_panel(
    n_prop(p = 0.3, moe = 0.03),
    retention = c(0.9, 0.9),
    design = "rotating",
    start = "gradual"
  )
  int <- plan
  expect_identical(int$n_entrants, ceiling(plan$continuous$n_entrants))
  expect_equal(int$n_in_sample, 3 * int$n_entrants)
  expect_equal(int$periods$n_entrants, rep(int$n_entrants, 4))
  expect_equal(int$n_resp, int$n_entrants * (1 + 0.9 + 0.81))
})

test_that("a panel whose whole recruitment exceeds the frame has no integer solution", {
  plan <- suppressWarnings(n_panel(
    prec_mean(var = 100, n = 100, N = 101),
    retention = c(1, 1),
    design = "rotating"
  ))
  expect_true(is.na(plan$n_entrants))
  expect_true(all(is.na(plan$waves[c("n_resp", "se", "moe")])))
  for (read in list(
    function() prec_panel(plan),
    function() as.integer(plan),
    function() survey::SE(plan),
    function() survey::cv(plan)
  )) {
    expect_error(
      read(),
      "no integer solution",
      class = "svyplan_error_no_solution"
    )
  }
  expect_warning(
    tab <- as.data.frame(plan),
    "no integer solution and its integer rows have missing results",
    class = "svyplan_warning_no_solution"
  )
  expect_identical(names(tab), c(".solution", names(plan$waves)))
  expect_true(all(is.na(tab[c("n_resp", "se", "moe")])))
  expect_identical(tab$retention, plan$waves$retention)
  both <- suppressWarnings(
    as.data.frame(plan, solution = c("integer", "continuous"))
  )
  expect_no_warning(as.data.frame(plan, solution = "continuous"))
  expect_identical(
    both$se[both$.solution == "continuous"],
    plan$continuous$waves$se
  )
  expect_warning(
    assessed <- prec_panel(plan, solution = "continuous"),
    "equal cohorts cannot be fielded"
  )
  expect_identical(assessed$params$solution, "continuous")
  expect_error(as.double(plan), class = "svyplan_error_no_solution")
  expect_match(format(plan), "recruit 33.33333 continuous]", fixed = TRUE)
})

test_that("prec_panel() of a fit assesses the solution asked for", {
  plan <- n_panel(n_prop(p = 0.3, moe = 0.03), retention = c(0.9, 0.9))
  whole <- prec_panel(plan)
  expect_identical(whole$params$solution, "integer")
  expect_equal(whole$n_issued, plan$n_issued)
  expect_equal(whole$se, plan$se, tolerance = 1e-12)
  cont <- prec_panel(plan, solution = "continuous")
  expect_identical(cont$params$solution, "continuous")
  expect_equal(cont$moe, 0.03, tolerance = 1e-12)
  out <- capture.output(print(cont))
  expect_true(any(grepl(
    sprintf(
      "^  issued +%s \\(continuous solution\\)$",
      .fmt_sig(plan$continuous$n_issued, 7L)
    ),
    out
  )))
  expect_false(any(grepl("^  whole units", out)))
  expect_true(any(grepl(
    "^  issued +1107 \\(integer solution\\)$",
    capture.output(print(whole))
  )))
  expect_error(
    prec_panel(whole, solution = "integer"),
    "only to sizes solved by a fit"
  )
})

test_that("as.data.frame() of a panel fit gives the wave table of a solution", {
  plan <- n_panel(n_prop(p = 0.3, moe = 0.03), retention = c(0.9, 0.9))
  both <- as.data.frame(plan, solution = c("integer", "continuous"))
  expect_identical(both$.solution, rep(c("integer", "continuous"), each = 3))
  expect_equal(both$n_resp[1:3], plan$waves$n_resp)
  expect_equal(both$n_resp[4:6], plan$continuous$waves$n_resp)
  given <- prec_panel(
    n_prop(p = 0.3, moe = 0.03),
    1107,
    retention = c(0.9, 0.9)
  )
  expect_identical(as.data.frame(given), given$waves)
  expect_error(
    as.data.frame(given, solution = "integer"),
    "only to sizes solved by a fit"
  )
})
