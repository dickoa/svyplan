## Console display of joint allocations and their assessments
##
## Values are parsed from their rows and compared with the object the
## display reads (rung 5), or with arithmetic on the inputs (rung 1).

joint_frame <- function() {
  data.frame(
    stratum = c("North urban", "North rural", "South urban"),
    region = c("North", "North", "South"),
    N = c(1000, 1800, 1200)
  )
}
joint_measures <- function() {
  data.frame(
    stratum = rep(joint_frame()$stratum, 2),
    name = rep(c("coverage", "income"), each = 3),
    p = c(0.5, 0.4, 0.6, NA, NA, NA),
    mean = c(NA, NA, NA, 50, 55, 60),
    sd = c(NA, NA, NA, 10, 12, 15)
  )
}
joint_targets <- function() {
  data.frame(
    name = c("coverage", "income"),
    domain = c(".overall", "region"),
    level = c(NA, "North"),
    cv = c(0.06, NA),
    moe = c(NA, 3)
  )
}
joint_fits <- function() {
  f <- joint_frame()
  m <- joint_measures()
  tg <- joint_targets()
  cluster <- data.frame(
    stratum = c("A", "B"),
    N = c(20000, 8000),
    N_1 = c(400, 160),
    cost_1 = 400,
    cost_2 = 40
  )
  coverage <- data.frame(
    stratum = c("A", "B"),
    name = "coverage",
    p = c(0.5, 0.4),
    icc_1 = 0.05
  )
  list(
    targets = n_alloc_joint(f, m, targets = tg),
    field_cap = n_alloc_joint(
      f,
      m,
      targets = tg,
      max_n_stratum = c("North urban" = 68)
    ),
    worst = n_alloc_joint(
      f,
      m,
      targets = tg,
      objective = c("coverage", "income"),
      budget = 400,
      objective_rule = "worst"
    ),
    capped = n_alloc_joint(
      f,
      m,
      targets = tg,
      objective = "income",
      budget = 400,
      max_n_stratum = c("North urban" = 60)
    ),
    slack = n_alloc_joint(
      f,
      m,
      objective = "income",
      budget = 1e6,
      max_n_stratum = c(50, 50, 50)
    ),
    free_take = n_alloc_joint(
      cluster,
      coverage,
      targets = data.frame(name = "coverage", cv = 0.1),
      take_2_min = 2,
      take_2_max = 20
    ),
    register = n_alloc_joint(
      data.frame(stratum = "A", N = 145000, take_2 = 10),
      coverage[1, ],
      targets = data.frame(name = "coverage", cv = 0.08),
      psu = data.frame(
        stratum = "A",
        psu_id = seq_len(100),
        N = c(rep(500, 90), rep(10000, 10))
      ),
      n_psu_per_zone = 2
    )
  )
}

row_value <- function(lines, label) {
  hit <- grep(sprintf("^  %s  ", label), lines, value = TRUE)
  sub(sprintf("^  %s +", label), "", hit)
}

test_that("joint prints and summaries fit 60 columns at width 60", {
  skip_on_cran()
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- joint_fits()
  shown <- c(
    fits,
    list(
      assessed = prec_alloc_joint(fits$targets, n = c(5, 5, 5)),
      assessed_budget = prec_alloc_joint(fits$capped, n = c(60, 200, 200))
    )
  )
  for (nm in names(shown)) {
    out <- c(
      capture.output(print(shown[[nm]])),
      capture.output(print(summary(shown[[nm]])))
    )
    expect_lte(max(nchar(out)), 60L, label = nm)
  }
})

test_that("a joint print reads the field design the object stores", {
  skip_on_cran()
  fits <- joint_fits()
  for (nm in names(fits)) {
    x <- fits[[nm]]
    out <- capture.output(print(x))
    expect_identical(
      row_value(out, "n"),
      .fmt_count_n(x$integer$n),
      info = nm
    )
    expect_identical(
      as.numeric(row_value(out, "cost")),
      round(x$integer$cost, 2),
      info = nm
    )
    oc <- x$integer$constraints
    if (nrow(oc) > 0L) {
      expect_identical(
        row_value(out, "targets"),
        sprintf("%d of %d pass", sum(oc$.pass), nrow(oc)),
        info = nm
      )
    }
  }
})

test_that("the bounds entry counts the field design, not the continuous one", {
  skip_on_cran()
  fits <- joint_fits()
  seen <- character(0)
  for (nm in names(fits)) {
    x <- fits[[nm]]
    status <- summary(x)$bounds$integer_status
    entry <- row_value(capture.output(print(x)), "bounds")
    active <- sum(status != "interior")
    if (active == 0L) {
      expect_length(entry, 0L)
    } else {
      expect_match(entry, sprintf("^%d active \\(", active), info = nm)
      seen <- c(seen, nm)
    }
    expect_identical(
      row_value(capture.output(print(summary(x))), "bounds"),
      if (active == 0L) "none active" else entry,
      info = nm
    )
  }
  # Coverage: three fixtures hold an active bound, and in one only the
  # field design reaches it.
  expect_setequal(seen, c("capped", "slack", "field_cap"))
  expect_true(all(
    summary(fits$field_cap)$bounds$continuous_status == "interior"
  ))
})

test_that("the print reports an unspent budget and the summary its cause", {
  skip_on_cran()
  x <- joint_fits()$slack
  expect_false(x$optimization$budget_binding)
  expect_identical(
    row_value(capture.output(print(x)), "budget")[1L],
    "1000000 (not binding, the allocation sits at its upper bounds)"
  )
})

test_that("an assessment over its budget states the excess", {
  x <- prec_alloc_joint(
    n_alloc_joint(
      joint_frame(),
      joint_measures(),
      objective = "income",
      budget = 400
    ),
    n = c(200, 200, 200)
  )
  # Rung 1: unit cost 1 per interview, 600 interviews against 400.
  expect_identical(
    row_value(capture.output(print(x)), "budget"),
    "400 (exceeded by 200)"
  )
  expect_identical(
    row_value(capture.output(print(summary(x))), "budget"),
    "400 (exceeded by 200)"
  )
})

test_that("the sensitivity table shows the stored slope of each binding target", {
  skip_on_cran()
  x <- joint_fits()$targets
  cc <- x$constraints
  b <- cc[cc$.binding, ]
  expect_gt(nrow(b), 0L)
  out <- capture.output(print(summary(x)))
  at <- grep("^Sensitivity of the binding targets$", out)
  expect_length(at, 1L)
  rows <- out[at + 1L + seq_len(nrow(b))]
  shown <- as.numeric(sub(".* ", "", rows))
  expect_identical(shown, as.numeric(.fmt_sig(b$.sensitivity)))
})

test_that("a register summary gives the split and the draws the print gives", {
  skip_on_cran()
  x <- joint_fits()$register
  expect_gt(sum(x$psu$.certainty), 0L)
  printed <- capture.output(print(x))
  summarized <- capture.output(print(summary(x)))
  # The summary adds the certainty sources after the count.
  expect_identical(
    sub(" .*", "", row_value(summarized, "certainty PSUs")),
    row_value(printed, "certainty PSUs")
  )
  expect_identical(
    row_value(summarized, "PSUs to draw"),
    row_value(printed, "PSUs to draw")
  )
  expect_identical(
    row_value(printed, "PSUs to draw"),
    sprintf(
      "%d of %d",
      x$integer$n_psu_draw,
      nrow(x$psu) - sum(x$psu$.certainty)
    )
  )
})

test_that("a pair of values keeps the digits that distinguish them", {
  expect_identical(.fmt_pair(0.0481783, 0.0481781), c("0.0481783", "0.0481781"))
  expect_identical(
    .fmt_pair(0.000370904, 0.000370851),
    c("0.00037090", "0.00037085")
  )
  expect_identical(.fmt_pair(0.05, 0.05), c("0.05000", "0.05000"))
  expect_identical(.fmt_pair(12.5, 3), c("12.50", "3.000"))
})

test_that("an amount keeps its cents and drops trailing zeros", {
  expect_identical(
    .fmt_amount(c(1920, 413.8, 12805.31, 0.5, 100)),
    c("1920", "413.8", "12805.31", "0.5", "100")
  )
})

## An assessment names the allocation it was computed on

test_that("an assessment states whether it read the integer, continuous or supplied design", {
  skip_on_cran()
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- joint_fits()
  cases <- list(
    list(
      prec_alloc_joint(fits$targets, solution = "continuous"),
      "continuous solution"
    ),
    list(prec_alloc_joint(fits$targets), "integer solution"),
    list(
      prec_alloc_joint(fits$targets, n = fits$targets$integer$detail$.n),
      "supplied allocation"
    ),
    list(prec_alloc_joint(fits$register), "integer solution")
  )
  for (case in cases) {
    a <- case[[1L]]
    basis <- case[[2L]]
    s <- summary(a)
    expect_identical(s$basis, basis)
    out <- capture.output(print(s))
    expect_identical(out[3L], .basis_heading(basis))
    expect_match(
      s$question,
      if (basis == "supplied allocation") "a supplied" else basis
    )
    shown <- row_value(capture.output(print(a)), "n")
    n <- a$params$achieved$n
    expect_identical(
      shown,
      paste0(
        .fmt_assessed_n(n),
        if (basis != "supplied allocation") sprintf(" (%s)", basis) else ""
      )
    )
    expect_identical(row_value(out, "n"), .fmt_assessed_n(n))
  }
  continuous <- cases[[1L]][[1L]]$params$achieved$n
  expect_false(continuous == sum(fits$targets$integer$detail$.n))
  expect_identical(summary(fits$targets)$basis, "integer solution")
})

test_that("a reassessment under changed inputs does not call the fit's allocation optimal", {
  skip_on_cran()
  fits <- joint_fits()
  a <- prec_alloc_joint(fits$targets, deff = 2)
  expect_false(all(a$detail$.pass))
  s <- summary(a)
  expect_identical(s$basis, "integer allocation from the original fit")
  expect_match(s$question, "under changed inputs", fixed = TRUE)
  expect_identical(
    capture.output(print(s))[3L],
    "Integer allocation from the original fit"
  )
  out <- capture.output(print(a))
  expect_match(out[2L], "(integer, from the original fit)", fixed = TRUE)
  expect_false(any(grepl("optimum", out)))
  expect_identical(
    summary(prec_alloc_joint(fits$targets))$basis,
    "integer solution"
  )
})

test_that("a fit's binding table names the continuous solve as its basis", {
  out <- capture.output(print(joint_fits()$targets))
  expect_false(any(out == "Binding"))
  i <- which(out == "Binding in the continuous solve")
  expect_length(i, 1L)
})
