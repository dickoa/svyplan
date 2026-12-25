## A precision print shows the sizes it evaluated

printed_numbers <- function(line) {
  as.numeric(regmatches(line, gregexpr("[0-9]+(\\.[0-9]+)?", line))[[1]])
}

prec_fits <- function() {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  list(
    prop = list(fit = n_prop(p = 0.3, moe = 0.15), prec = prec_prop),
    mean = list(fit = n_mean(var = 100, moe = 5), prec = prec_mean),
    ratio = list(
      fit = n_ratio(
        r = 2,
        cv_num = 1.1,
        cv_den = 0.6,
        component_cor = 0.7,
        cv = 0.05
      ),
      prec = prec_ratio
    ),
    change = list(
      fit = n_change(var = 100, moe = 2, overlap = 0.5, overlap_cor = 0.6),
      prec = prec_change
    ),
    pooled = list(
      fit = n_pooled(
        var = 100,
        moe = 2,
        occasions = 4,
        overlap = 0.75,
        cor_decay = 0.8
      ),
      prec = prec_pooled
    ),
    alloc = list(fit = n_alloc(frame, cv = 0.01), prec = prec_alloc)
  )
}

test_that("a fit prints its continuous size, labeled, with its precision", {
  for (case in prec_fits()) {
    fit <- case$fit
    expect_false(all(fit$continuous$n == floor(fit$continuous$n)))
    pr <- case$prec(fit, solution = "continuous")
    if (!is.null(fit$continuous$moe)) {
      expect_equal(pr$moe, fit$continuous$moe, tolerance = 1e-10)
    }
    out <- capture.output(print(pr))
    expect_true(any(grepl("continuous solution\\)$", out[1:2])))
    shown <- printed_numbers(out[2])
    expect_equal(shown[1], sum(fit$continuous$n), tolerance = 1e-6)
  }
})

test_that("a size override prints the whole size, unlabeled, at its precision", {
  for (case in prec_fits()) {
    fit <- case$fit
    whole <- if (inherits(fit, "svyplan_alloc")) {
      fit$detail$.n
    } else {
      ceiling(fit$continuous$n)
    }
    pr <- case$prec(fit, n = whole)
    expect_null(pr$params$solution)
    out <- capture.output(print(pr))
    expect_false(any(grepl("continuous solution", out[1:2])))
    expect_equal(printed_numbers(out[2])[1], sum(whole))
  }
  fit <- n_prop(p = 0.3, moe = 0.15)
  expect_equal(prec_prop(fit, n = 36)$moe, prec_prop(p = 0.3, n = 36)$moe)
  expect_lt(prec_prop(fit, n = 36)$moe, fit$continuous$moe)
})

test_that("the allocation header names the design", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  fit <- n_alloc(frame, cv = 0.01)
  out <- capture.output(print(prec_alloc(fit, solution = "continuous")))
  expect_identical(out[1], "Stratified allocation precision (3 strata)")
  expect_match(out[2], "^  n +[0-9.]+ \\(continuous solution\\)$")
  out <- capture.output(print(prec_alloc(fit)))
  expect_match(out[2], "^  n +[0-9]+ \\(integer solution\\)$")
  out <- capture.output(print(prec_alloc(frame, n = c(200, 150, 100))))
  expect_identical(out[1], "Stratified allocation precision (3 strata)")
  expect_identical(out[2], "  n     450")
})

test_that("an override of the assumptions keeps the label", {
  fit <- n_prop(p = 0.3, moe = 0.15)
  out <- capture.output(print(prec_prop(
    fit,
    method = "wilson",
    solution = "continuous"
  )))
  expect_identical(out[1], "Sampling precision for proportion (Wilson)")
  expect_match(out[2], "^  n +[0-9.]+ \\(continuous, from the original fit\\)$")
})

test_that("typed fractional sizes print as given, with no label", {
  out <- capture.output(print(prec_prop(p = 0.3, n = 35.3)))
  expect_identical(out[1], "Sampling precision for proportion (Wald)")
  expect_match(out[2], "^  n +35.3$")
  out <- capture.output(print(prec_prop(p = 0.3, n = 35.3, resp_rate = 0.8)))
  expect_equal(
    vapply(out[2:3], printed_numbers, 0, USE.NAMES = FALSE),
    c(35.3, round(35.3 * 0.8, 1))
  )
  out <- capture.output(print(prec_mean(var = 100, n = 15.5)))
  expect_identical(out[2], "  n            15.5")
  out <- capture.output(print(prec_change(
    var = 100,
    n = 134.5,
    resp_rate = 0.8
  )))
  expect_equal(
    vapply(out[2:3], function(l) printed_numbers(l)[1L], 0, USE.NAMES = FALSE),
    c(134.5, 134.5 * 0.8)
  )
  out <- capture.output(print(prec_pooled(var = 100, n = 61.5, occasions = 4)))
  expect_identical(out[2], "  n per occasion  61.5")
  expect_match(out[length(out)], "occasions = 4,")
})

test_that("typed whole sizes print as counts, net counts as expectations", {
  out <- capture.output(print(prec_prop(p = 0.3, n = 36, resp_rate = 0.7)))
  expect_identical(
    out[2:3],
    c(
      "  n                     36",
      "  expected respondents  25.2"
    )
  )
  out <- capture.output(print(prec_change(
    var = 100,
    n = c(800, 400),
    resp_rate = 0.7
  )))
  expect_identical(
    out[2:3],
    c(
      "  n                     800 then 400",
      "  expected respondents  560.0 then 280.0"
    )
  )
})

test_that("the change fit print keeps its whole sample to field", {
  fit <- n_change(
    var = 100,
    moe = 2,
    overlap = 0.5,
    overlap_cor = 0.6,
    resp_rate = 0.8
  )
  out <- capture.output(print(fit))
  expect_identical(
    out[2:3],
    c(
      sprintf("  n per occasion        %d", ceiling(fit$continuous$n)),
      sprintf(
        "  expected respondents  %.1f per occasion",
        ceiling(fit$continuous$n) * 0.8
      )
    )
  )
})

test_that("the two-phase print shows both phases as evaluated", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5),
    resp_rate = c(0.8, 0.7)
  )
  fit <- n_twophase(frame, cv = 0.02, phase1_cost = 1, resp_rate = 0.9)
  pr <- prec_twophase(fit, solution = "continuous")
  expect_equal(pr$cv, fit$continuous$cv, tolerance = 1e-10)
  out <- capture.output(print(pr))
  expect_identical(out[1], "Two-phase precision (2 phase-2 strata)")
  expect_match(out[2], "^  n_phase1 +[0-9.]+ \\(continuous solution\\)$")
  shown <- vapply(out[2:3], function(l) printed_numbers(l)[2L], 0)
  expect_equal(unname(shown), unname(fit$continuous$n), tolerance = 1e-6)
  expect_equal(
    printed_numbers(out[4]),
    round(
      c(fit$continuous$n[["n_phase1"]] * 0.9, 1, sum(pr$detail$.n_resp), 2),
      1
    ),
    tolerance = 1e-6
  )
  frame$nu <- c(0.4, 0.6)
  frame$resp_rate <- NULL
  out <- capture.output(print(prec_twophase(
    frame,
    n_phase1 = 2000,
    phase1_cost = 1
  )))
  expect_identical(out[1], "Two-phase precision (2 phase-2 strata)")
  expect_identical(out[2:3], c("  n_phase1     2000", "  n_phase2     960"))
})
