test_that("prec_cluster computes CV for 2-stage", {
  result <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)
  expect_s3_class(result, "svyplan_prec")
  expect_equal(result$type, "cluster")

  cv_exp <- sqrt(1 * 1 / (50 * 12) * (1 + 0.05 * (12 - 1)))
  expect_equal(result$cv, cv_exp, tolerance = 1e-6)
  expect_true(is.na(result$se))
  expect_true(is.na(result$moe))
})

test_that("prec_cluster computes CV for 3-stage", {
  result <- prec_cluster(n = c(50, 12, 8), icc = c(0.01, 0.05), unit_relvar = 1)
  expect_s3_class(result, "svyplan_prec")

  cv_exp <- sqrt(
    1 / (50 * 12 * 8) * (1 * 0.01 * 12 * 8 + (1 - 0.01) * (1 + 0.05 * (8 - 1)))
  )
  expect_equal(result$cv, cv_exp, tolerance = 1e-6)
})

test_that("prec_cluster with stage-1 resp_rate deflates stage-1", {
  base <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)
  rr <- prec_cluster(
    n = c(50, 12),
    icc = 0.05,
    resp_rate = c(0.8, 1),
    unit_relvar = 1
  )
  cv_exp <- sqrt(1 / (40 * 12) * (1 + 0.05 * 11))
  expect_equal(rr$cv, cv_exp, tolerance = 1e-6)
  expect_true(rr$cv > base$cv)
})

test_that("prec_cluster.svyplan_cluster keeps the stage_cost metadata", {
  s1 <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  p1 <- prec_cluster(s1)
  expect_equal(unname(p1$params$stage_cost), c(500, 50))
  expect_equal(names(p1$params$stage_cost), c("stage_1", "stage_2"))
  expect_equal(p1$params$budget, 100000)
})

test_that("prec_cluster validates inputs", {
  expect_error(prec_cluster(n = 10, icc = 0.05, unit_relvar = 1), "length >= 2")
  expect_error(
    prec_cluster(n = c(50, -1), icc = 0.05, unit_relvar = 1),
    "positive"
  )
  expect_error(
    prec_cluster(n = c(50, 12), icc = c(0.05, 0.1), unit_relvar = 1),
    "must have length"
  )
})

test_that("NA in n is an error in prec_cluster", {
  expect_error(prec_cluster(n = c(50, NA), icc = 0.05, unit_relvar = 1), "NA")
})

test_that("an infinite n is an error in prec_cluster", {
  expect_error(
    prec_cluster(n = c(Inf, 10), icc = 0.05, unit_relvar = 1),
    "finite"
  )
})

test_that("prec_cluster prints cluster format", {
  result <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)
  out <- capture.output(print(result))
  expect_identical(out[1], "Cluster precision (2 stages)")
  expect_identical(out[2], "  design       50 x 12")
  expect_identical(out[3], "  n            600")
  expect_match(out[4], "^  cv +0\\.[0-9]+$")
})

test_that("a negative unit_relvar is an error in prec_cluster", {
  expect_error(
    prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = -1),
    "unit_relvar.*positive"
  )
})

test_that("a zero unit_relvar is an error in prec_cluster", {
  expect_error(
    prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 0),
    "unit_relvar.*positive"
  )
})

test_that("a negative var_ratio is an error in prec_cluster", {
  expect_error(
    prec_cluster(n = c(50, 12), icc = 0.05, var_ratio = -1, unit_relvar = 1),
    "var_ratio.*positive"
  )
})

test_that("an NA var_ratio is an error in prec_cluster", {
  expect_error(
    prec_cluster(n = c(50, 12), icc = 0.05, var_ratio = NA, unit_relvar = 1),
    "var_ratio.*positive"
  )
})

test_that("prec_cluster accepts named n vectors and reorders", {
  ref2 <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)
  named2 <- prec_cluster(
    n = c(stage_2 = 12, stage_1 = 50),
    icc = 0.05,
    unit_relvar = 1
  )
  expect_equal(named2$cv, ref2$cv, tolerance = 1e-10)
  expect_equal(names(named2$params$n), c("stage_1", "stage_2"))

  custom2 <- prec_cluster(n = c(ea = 50, hh = 12), icc = 0.05, unit_relvar = 1)
  expect_equal(custom2$cv, ref2$cv, tolerance = 1e-10)
  expect_equal(names(custom2$params$n), c("ea", "hh"))

  ref3 <- prec_cluster(n = c(50, 12, 8), icc = c(0.01, 0.05), unit_relvar = 1)
  named3 <- prec_cluster(
    n = c(stage_3 = 8, stage_1 = 50, stage_2 = 12),
    icc = c(0.01, 0.05),
    unit_relvar = 1
  )
  expect_equal(named3$cv, ref3$cv, tolerance = 1e-10)
  expect_equal(names(named3$params$n), c("stage_1", "stage_2", "stage_3"))

  expect_error(
    prec_cluster(n = c(a = 50, a = 12), icc = 0.05, unit_relvar = 1),
    "duplicate names"
  )
  expect_error(
    prec_cluster(n = c(a = 50, 12), icc = 0.05, unit_relvar = 1),
    "non-empty"
  )
})

## The two entry modes refuse each other's arguments

test_that("the scalar sizes and moments are an error in the several-indicators mode", {
  ind <- data.frame(name = "y", p = 0.3, n_1 = 60, take_2 = 12, icc_1 = 0.05)
  refused <- list(n = c(60, 12), icc = 0.05, unit_relvar = 2, var_ratio = 1.2)
  columns <- c(
    n = "n_1",
    icc = "icc_1",
    unit_relvar = "unit_relvar",
    var_ratio = "var_ratio_1"
  )
  for (nm in names(refused)) {
    expect_error(
      do.call(prec_cluster, c(list(x = ind), refused[nm])),
      sprintf(
        "'%s' is supplied in the 'indicators' column '%s'",
        nm,
        columns[[nm]]
      ),
      info = nm
    )
  }
})

test_that("the several-indicators arguments are an error in the scalar mode", {
  expect_error(
    prec_cluster(
      n = c(50, 12),
      icc = 0.05,
      domains = "region",
      unit_relvar = 1
    ),
    "'domains' applies only when the first argument to prec_cluster\\(\\) is an indicator data frame"
  )
})

test_that("a scalar icc is an error in prec_cluster.data.frame() and indicators= directs to the first argument", {
  ind <- data.frame(name = "y", p = 0.3, n_1 = 60, take_2 = 12, icc_1 = 0.05)
  expect_error(
    prec_cluster(ind, icc = 0.05, unit_relvar = 1),
    "supplied in the 'indicators' column"
  )
  expect_error(
    prec_cluster(indicators = ind),
    "pass the indicator table as the first argument"
  )
})

test_that("scalar costs are recorded for the round trip", {
  p <- prec_cluster(
    n = c(50, 12),
    icc = 0.05,
    stage_cost = c(500, 50),
    unit_relvar = 1
  )
  expect_equal(unname(p$params$stage_cost), c(500, 50))
  expect_s3_class(n_cluster(p), "svyplan_cluster")
  expect_error(
    prec_cluster(
      n = c(50, 12),
      icc = 0.05,
      stage_cost = c(500, 50, 20),
      unit_relvar = 1
    ),
    "must have length 2"
  )
})

## Expected takes and printed counts

test_that("the indicator table requires a take of at least one response per row", {
  expect_error(
    prec_cluster(c(100, 2), icc = 0.05, resp_rate = 0.1, unit_relvar = 1),
    "expects 0.2 responses per unit"
  )
  expect_error(
    prec_cluster(data.frame(
      name = "a",
      p = 0.5,
      n_1 = 100,
      take_2 = 2,
      resp_rate = 0.1,
      icc_1 = 0.05
    )),
    "'resp_rate' = 0.1 for indicator 'a' expects 0.2"
  )
  expect_error(
    n_cluster(
      data.frame(name = "a", p = 0.5, cv = 0.1, resp_rate = 0.1, icc_1 = 0.05),
      stage_cost = c(500, 50),
      stage_n = c(NA, 2)
    ),
    "for indicator 'a' expects 0.2"
  )
  expect_error(
    prec_cluster(data.frame(
      name = c("a", "b"),
      p = 0.5,
      n_1 = 100,
      take_2 = 4,
      take_3 = 5,
      resp_rate_2 = c(1, 0.2),
      icc_1 = 0.05,
      icc_2 = 0.1
    )),
    "'take_2' = 4 at 'resp_rate_2' = 0.2 for indicator 'b'"
  )
  expect_no_error(
    prec_cluster(data.frame(
      name = "a",
      p = 0.5,
      n_1 = 100,
      take_2 = 10,
      resp_rate = 0.1,
      icc_1 = 0.05
    ))
  )
})

test_that("the printed net count includes every stage rate", {
  out <- capture.output(print(prec_cluster(
    c(100, 20),
    icc = 0.05,
    resp_rate = c(0.5, 0.5),
    unit_relvar = 1
  )))
  expect_true("  n                     2000" %in% out)
  expect_true("  expected respondents  500.0" %in% out)
  out3 <- capture.output(print(prec_cluster(
    c(10, 5, 4),
    icc = c(0.05, 0.1),
    resp_rate = c(1, 0.5, 1),
    unit_relvar = 1
  )))
  expect_true("  expected respondents  100.0" %in% out3)
})

test_that("the table and scalar cluster paths agree where a take falls below one", {
  cases <- list(
    list(
      stage_cost = c(500, 50),
      icc = 0.05,
      ind = list(icc_1 = 0.05),
      cv = 0.05,
      stage_n = c(2000, NA),
      unit_relvar = 1
    ),
    list(
      stage_cost = c(500, 50, 5),
      icc = c(0.05, 0.1),
      ind = list(icc_1 = 0.05, icc_2 = 0.1),
      cv = 0.1,
      stage_n = c(80, NA, 5),
      unit_relvar = 1
    ),
    list(
      stage_cost = c(500, 50, 5),
      icc = c(0.05, 0.1),
      ind = list(icc_1 = 0.05, icc_2 = 0.1),
      cv = 0.1,
      stage_n = c(80, 10, NA),
      unit_relvar = 1
    ),
    list(
      stage_cost = c(500, 50, 5),
      icc = c(0.8, 0.1),
      ind = list(icc_1 = 0.8, icc_2 = 0.1),
      cv = 0.05,
      unit_relvar = 1
    )
  )
  for (k in cases) {
    fixed <- k[intersect("stage_n", names(k))]
    s <- suppressWarnings(do.call(
      n_cluster,
      c(
        list(
          stage_cost = k$stage_cost,
          icc = k$icc,
          cv = k$cv,
          unit_relvar = 7 / 3
        ),
        fixed
      )
    ))
    m <- do.call(
      n_cluster,
      c(
        list(
          x = do.call(data.frame, c(list(p = 0.3, cv = k$cv), k$ind)),
          stage_cost = k$stage_cost
        ),
        fixed
      )
    )
    expect_equal(
      unname(m$continuous$n),
      unname(s$continuous$n),
      tolerance = 1e-6
    )
    expect_equal(m$continuous$cv, s$continuous$cv, tolerance = 1e-6)
    expect_equal(m$continuous$cost, s$continuous$cost, tolerance = 1e-6)
  }
})

test_that("a fractional take is an error at every stage", {
  expect_error(
    prec_cluster(data.frame(
      name = "p",
      p = 0.5,
      n_1 = 100,
      take_2 = 0.5,
      icc_1 = 0.05
    )),
    "'take_2' = 0.5 at 'resp_rate' = 1 for indicator 'p'"
  )
  expect_error(
    prec_cluster(data.frame(
      name = "p",
      p = 0.5,
      n_1 = 100,
      take_2 = 4,
      take_3 = 0.5,
      icc_1 = 0.05,
      icc_2 = 0.1
    )),
    "'take_3' = 0.5"
  )
  expect_error(
    prec_cluster(data.frame(
      name = "p",
      p = 0.5,
      n_1 = 100,
      take_2 = 0.5,
      take_3 = 4,
      icc_1 = 0.05,
      icc_2 = 0.1
    )),
    "'take_2' = 0.5 at 'resp_rate_2'"
  )
})

## The printed sizes are the ones evaluated

printed_numbers <- function(line) {
  clean <- gsub("stage_[0-9]+", "", line)
  as.numeric(regmatches(clean, gregexpr("[0-9]+(\\.[0-9]+)?", clean))[[1]])
}

test_that("a fit prints its continuous solution, labeled, with its cv", {
  fits <- list(
    n_cluster(
      stage_cost = c(1050, 105),
      icc = 0.166,
      unit_relvar = 0.673,
      budget = 5800
    ),
    n_cluster(
      stage_cost = c(500, 100, 10),
      icc = c(0.1, 0.05),
      budget = 20000,
      unit_relvar = 1
    )
  )
  for (fit in fits) {
    expect_false(all(fit$continuous$n == floor(fit$continuous$n)))
    pr <- prec_cluster(fit, solution = "continuous")
    expect_equal(pr$cv, fit$continuous$cv, tolerance = 1e-10)
    out <- capture.output(print(pr))
    expect_match(out[1], "^Cluster precision \\([23] stages\\)$")
    expect_match(out[3], "\\(continuous solution\\)$")
    shown <- c(printed_numbers(out[2]), printed_numbers(out[3]))
    expect_equal(
      shown,
      c(unname(fit$continuous$n), prod(fit$continuous$n)),
      tolerance = 1e-6
    )
    expect_equal(
      as.numeric(sub("^  cv +", "", grep("^  cv ", out, value = TRUE))),
      fit$continuous$cv,
      tolerance = 1e-3
    )
  }
})

test_that("the field design of a fit is read by passing its whole sizes", {
  fit <- n_cluster(
    stage_cost = c(1050, 105),
    icc = 0.166,
    unit_relvar = 0.673,
    budget = 5800
  )
  pr <- prec_cluster(n = fit$n, icc = 0.166, unit_relvar = 0.673)
  expect_equal(pr$cv, fit$cv, tolerance = 1e-10)
  out <- capture.output(print(pr))
  expect_identical(out[1], "Cluster precision (2 stages)")
  expect_equal(
    c(printed_numbers(out[2]), printed_numbers(out[3])),
    c(unname(fit$n), fit$total_n)
  )
})

test_that("supplied fractional sizes print as given, with no label", {
  out <- capture.output(print(prec_cluster(
    n = c(3.2, 7.1),
    icc = 0.1,
    unit_relvar = 1
  )))
  expect_identical(out[1], "Cluster precision (2 stages)")
  expect_equal(
    c(printed_numbers(out[2]), printed_numbers(out[3])),
    c(3.2, 7.1, 22.72)
  )
  out <- capture.output(print(prec_cluster(
    n = c(3.2, 7.1),
    icc = 0.1,
    resp_rate = c(0.5, 0.8),
    unit_relvar = 1
  )))
  expect_equal(
    c(
      printed_numbers(out[2]),
      printed_numbers(out[3]),
      printed_numbers(out[4])
    ),
    c(3.2, 7.1, 22.72, round(22.72 * 0.4, 1))
  )
})
