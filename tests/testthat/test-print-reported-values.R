## Printed values against the inputs, the object and the summary
##
## Each test parses a number from its line and does not pin the whole line,
## so it holds through a relayout of the display. The oracle is arithmetic
## on the inputs (rung 1) unless a comment says otherwise.

print_lines <- function(x) capture.output(print(x))

## The numbers that follow `label` on the printed lines, in order
printed_after <- function(lines, label) {
  m <- regmatches(lines, regexec(paste0(label, "([-0-9.e+]+)"), lines))
  as.numeric(vapply(Filter(length, m), `[`, "", 2L))
}

floor_frame <- function() {
  data.frame(
    stratum = c("A", "B", "C"),
    region = c("North", "North", "South"),
    N = c(2000, 3000, 1500),
    unit_cost = c(10, 12, 15)
  )
}
floor_measures <- function() {
  data.frame(
    stratum = c("A", "B", "C"),
    name = "y",
    mean = c(50, 60, 55),
    sd = c(10, 14, 12)
  )
}
floor_fit <- function() {
  n_alloc_joint(
    floor_frame(),
    measures = floor_measures(),
    targets = data.frame(name = "y", cv = 0.03),
    min_n_domain = data.frame(domain = "region", level = "South", min_n = 20)
  )
}
bound_fit <- function() {
  n_alloc_joint(
    floor_frame(),
    measures = floor_measures(),
    targets = data.frame(name = "y", cv = 0.03),
    min_n_stratum = c(A = 1, B = 1, C = 15)
  )
}

## T1. A missed domain floor is named in the joint precision print

test_that("prec_alloc_joint() print names a missed floor and its level", {
  out <- print_lines(prec_alloc_joint(floor_fit(), n = c(200, 200, 10)))
  expect_true(any(grepl("^  domain floors +0 of 1 met$", out)))
  expect_identical(
    out[grep("^Missed domain floors$", out) + 1:2],
    c("domain  level  required  achieved", "region  South        20        10")
  )
  expect_true(any(grepl("^  targets +1 of 1 pass$", out)))
})

test_that("prec_alloc_joint() print states floors that pass", {
  out <- print_lines(prec_alloc_joint(floor_fit(), n = c(200, 200, 30)))
  expect_true(any(grepl("^  domain floors +1 of 1 met$", out)))
  expect_false(any(grepl("South", out, fixed = TRUE)))
})

## T2. summary()$overall$feasible is the verdict predict() reports

test_that("overall$feasible matches predict()$.feasible on joint assessments", {
  cases <- list(
    bound_violated = prec_alloc_joint(bound_fit(), n = c(200, 200, 10)),
    floor_missed = prec_alloc_joint(floor_fit(), n = c(200, 200, 10)),
    all_met = prec_alloc_joint(bound_fit(), n = c(200, 200, 30))
  )
  expected <- c(bound_violated = FALSE, floor_missed = FALSE, all_met = TRUE)
  checked <- character(0)
  for (nm in names(cases)) {
    s <- summary(cases[[nm]])
    expect_identical(s$overall$feasible, expected[[nm]], info = nm)
    # Rung 5: the same verdict through predict().
    expect_identical(
      s$overall$feasible,
      predict(cases[[nm]], data.frame(deff = 1))$.feasible,
      info = nm
    )
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(expected))
})

test_that("all_pass keeps its scope next to feasible", {
  s <- summary(prec_alloc_joint(bound_fit(), n = c(200, 200, 10)))
  expect_true(s$overall$all_pass)
  expect_identical(s$overall$n_bound_violations, 1L)
  expect_false(s$overall$feasible)
  expect_true(summary(bound_fit())$overall$feasible)
})

## T3. The expected yield is the whole count times the net rate

test_that("every printed yield is the fielded count times the net rate", {
  # Each case gives the object, the label before the yield, and the yield
  # from the inputs: the whole count the print shows times the net rate.
  cases <- list(
    n_prop = list(
      n_prop(p = 0.3, moe = 0.33, resp_rate = 0.9),
      "expected respondents +",
      9 * 0.9
    ),
    n_prop_wilson = list(
      n_prop(
        p = 0.1,
        moe = 0.03,
        method = "wilson",
        deff = 1.5,
        resp_rate = 0.8,
        N = 10000,
        alpha = 0.1
      ),
      "expected respondents +",
      492 * 0.8
    ),
    n_prop_eligible = list(
      n_prop(p = 0.3, moe = 0.05, resp_rate = 0.9, eligible_per_unit = 1.7),
      "eligible respondents +",
      211 * 0.9 * 1.7
    ),
    n_mean = list(
      n_mean(var = 225, moe = 2, deff = 1.5, resp_rate = 0.7, N = 5000),
      "expected respondents +",
      435 * 0.7
    ),
    n_ratio = list(
      n_ratio(
        r = 0.5,
        cv_num = 1,
        cv_den = 0.8,
        component_cor = 0.3,
        moe = 0.05,
        resp_rate = 0.85
      ),
      "expected respondents +",
      525 * 0.85
    ),
    n_change = list(
      n_change(p = c(0.3, 0.25), moe = 0.03, resp_rate = 0.85),
      "^  expected respondents +",
      1997 * 0.85
    ),
    n_pooled_5 = list(
      n_pooled(p = 0.3, moe = 0.32, resp_rate = 0.9, occasions = 2),
      "^  expected respondents +",
      5 * 0.9
    ),
    n_pooled_8 = list(
      n_pooled(p = 0.3, moe = 0.241, resp_rate = 0.9, occasions = 2),
      "^  expected respondents +",
      8 * 0.9
    ),
    prec_prop = list(
      prec_prop(p = 0.3, n = 400, resp_rate = 0.85),
      "^  expected respondents +",
      340
    ),
    prec_pooled = list(
      prec_pooled(p = 0.3, n = 8, occasions = 2, resp_rate = 0.9),
      "^  expected respondents +",
      8 * 0.9
    ),
    prec_change = list(
      prec_change(p = c(0.3, 0.25), n = 1189, resp_rate = 0.85),
      "^  expected respondents +",
      1189 * 0.85
    ),
    n_cluster = list(
      n_cluster(
        stage_cost = c(1000, 200, 30),
        icc = c(0.03, 0.08),
        budget = 100000,
        unit_relvar = 2,
        resp_rate = 0.833
      ),
      "^  expected respondents +",
      1200 * 0.833
    ),
    power_prop = list(
      power_prop(p1 = 0.3, p2 = 0.25, power = 0.8, resp_rate = 0.85),
      "^  expected respondents +",
      1469 * 0.85
    ),
    power_prop_ratio = list(
      power_prop(p1 = 0.3, p2 = 0.25, power = 0.8, resp_rate = 0.85, ratio = 2),
      "^  expected respondents +",
      3242 * 0.85
    )
  )
  checked <- character(0)
  for (nm in names(cases)) {
    out <- print_lines(cases[[nm]][[1L]])
    shown <- printed_after(out, cases[[nm]][[2L]])
    expect_length(shown, 1L)
    expect_lte(abs(shown - cases[[nm]][[3L]]), 0.05 + 1e-9, label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(cases))
})

test_that("the printed yield equals the respondents summary() reports", {
  fits <- list(
    n_prop = n_prop(p = 0.3, moe = 0.33, resp_rate = 0.9),
    n_mean = n_mean(var = 225, moe = 2, deff = 1.5, resp_rate = 0.7),
    n_pooled = n_pooled(p = 0.3, moe = 0.241, resp_rate = 0.9, occasions = 2)
  )
  labels <- c(
    n_prop = "expected respondents +",
    n_mean = "expected respondents +",
    n_pooled = "expected respondents +"
  )
  for (nm in names(fits)) {
    shown <- printed_after(print_lines(fits[[nm]]), labels[[nm]])
    # Rung 5: the summary's own value.
    resp <- summary(fits[[nm]])$sizes[["respondents"]]
    expect_identical(shown, as.numeric(sprintf("%.1f", resp)), info = nm)
  }
  ch <- n_change(p = c(0.3, 0.25), moe = 0.03, resp_rate = 0.85)
  expect_identical(
    printed_after(print_lines(ch), "expected respondents +"),
    as.numeric(sprintf("%.1f", summary(ch)$n$respondents))
  )
})

## T4. Rounding keeps a valid target, measure or probability

test_that("a small target or measure keeps three significant digits", {
  cases <- list(
    moe_prop = list(n_prop(p = 0.3, moe = 0.0004), "moe +", 0.0004),
    moe_mean = list(n_mean(var = 4, moe = 0.0004), "moe +", 0.0004),
    cv_prop = list(n_prop(p = 0.3, cv = 0.00004), "cv +", 0.00004),
    rmoe_prop = list(n_prop(p = 0.3, rmoe = 0.0004), "rmoe +", 0.0004),
    rmoe_pooled = list(
      n_pooled(p = 0.3, rmoe = 0.0004, occasions = 2),
      "rmoe +",
      0.0004
    ),
    se_prec = list(
      prec_prop(p = 0.9996, n = 1000),
      "^  se +",
      sqrt(0.9996 * 0.0004 / 1000)
    ),
    cv_prec_mean = list(
      prec_mean(var = 1e-6, n = 1e6, mean = 10),
      "^  cv +",
      sqrt(1e-6 / 1e6) / 10
    )
  )
  checked <- character(0)
  for (nm in names(cases)) {
    shown <- printed_after(print_lines(cases[[nm]][[1L]]), cases[[nm]][[2L]])
    want <- cases[[nm]][[3L]]
    expect_length(shown, 1L)
    expect_lte(abs(shown - want), 5e-3 * want, label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(cases))
})

test_that("an allocation cv keeps three significant digits", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(1e6, 2e6),
    sd = c(1, 2),
    mean = c(1e4, 1e4)
  )
  x <- n_alloc(frame, cv = 0.00004)
  shown <- printed_after(print_lines(x), "^  cv +")
  # Rung 5: the field cv the object stores.
  expect_lte(abs(shown - x$cv), 5e-3 * x$cv)
})

test_that("a target prints as the user gave it, with its level", {
  out <- print_lines(n_prop(p = 0.3, moe = 0.05))
  expect_true("  moe             0.05 at 95%" %in% out)
  out <- print_lines(n_prop(p = 0.3, moe = 0.0375, alpha = 0.1))
  expect_true("  moe             0.0375 at 90%" %in% out)
  out <- print_lines(n_prop(p = 0.3, cv = 0.05))
  expect_true("  cv              0.05" %in% out)
})

test_that("a probability inside (0, 1) never prints as a bound", {
  p <- 0.9999999
  cases <- list(
    n_pooled = list(n_pooled(p = p, moe = 1e-5, occasions = 2), "p = "),
    n_change = list(n_change(p = c(0.3, p), moe = 0.05), "p = \\(0.3, "),
    power_prop = list(power_prop(p1 = 0.3, p2 = p), "p2 = ")
  )
  checked <- character(0)
  for (nm in names(cases)) {
    shown <- printed_after(print_lines(cases[[nm]][[1L]]), cases[[nm]][[2L]])
    expect_length(shown, 1L)
    expect_true(shown > 0 && shown < 1, label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(cases))
})

## T5. The precision print states the design effect

test_that("prec_prop() and prec_mean() print the design effect", {
  out <- print_lines(prec_prop(p = 0.3, n = 400, deff = 1.5))
  expect_identical(printed_after(out, "deff = "), 1.5)
  out <- print_lines(prec_mean(var = 4, n = 400, deff = 2))
  expect_identical(printed_after(out, "deff = "), 2)
})

## T6. Allocation prints show the field design only

test_that("n_alloc() print shows no continuous design", {
  frame <- data.frame(
    stratum = c("Urban", "Rural", "Periurban", "Remote"),
    N = c(12000, 35000, 8000, 2500),
    sd = c(15, 22, 18, 25),
    unit_cost = c(40, 80, 55, 120),
    mean = c(100, 85, 92, 70)
  )
  x <- n_alloc(frame, budget = 50000, alloc = "optimal", min_n_stratum = 30)
  out <- print_lines(x)
  expect_false(any(grepl("continuous", out, fixed = TRUE)))
  expect_identical(printed_after(out, "^  n +"), as.numeric(x$n))
})

test_that("n_alloc_joint() print gives the field value of the binding target", {
  frame <- data.frame(
    stratum = c("Urban", "Rural", "Remote"),
    N = c(10000, 30000, 5000),
    unit_cost = c(40, 75, 110)
  )
  meas <- data.frame(
    stratum = rep(c("Urban", "Rural", "Remote"), 2),
    name = rep(c("income", "expenditure"), each = 3),
    sd = c(15, 22, 28, 10, 14, 18),
    mean = c(100, 80, 65, 80, 65, 55)
  )
  x <- n_alloc_joint(
    frame,
    measures = meas,
    targets = data.frame(name = c("income", "expenditure"), cv = c(0.05, 0.04))
  )
  out <- print_lines(x)
  expect_false(any(grepl("continuous solution", out, fixed = TRUE)))
  bind <- x$continuous$constraints$constraint[x$continuous$constraints$.binding]
  field <- x$constraints
  want <- field$.achieved[field$constraint == bind]
  # Rung 5: the field value the object stores, which differs from the
  # continuous one on this fixture.
  expect_false(isTRUE(all.equal(
    want,
    x$continuous$constraints$.achieved[x$continuous$constraints$.binding]
  )))
  row <- out[grep("^Binding in the continuous solve$", out) + 2L]
  expect_identical(printed_after(row, "cv [0-9.]+ +"), signif(want, 4))
})

## T7. The summary question names the allocation in lowercase

test_that("the allocation question keeps a proper name only", {
  frame <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(12000, 35000),
    sd = c(15, 22),
    unit_cost = c(40, 80),
    mean = c(100, 85)
  )
  want <- c(
    proportional = "proportional",
    neyman = "Neyman",
    optimal = "optimal",
    power = "power"
  )
  for (a in names(want)) {
    q <- summary(n_alloc(frame, budget = 5000, alloc = a))$question
    expect_true(grepl(paste("best", want[[a]], "allocation"), q), info = a)
  }
})

## T8. Scalar sizes in the block layout

scalar_fixtures <- function() {
  list(
    plain = n_prop(p = 0.3, moe = 0.05),
    wilson = n_prop(
      p = 0.1,
      moe = 0.03,
      method = "wilson",
      deff = 1.5,
      resp_rate = 0.8,
      N = 10000,
      alpha = 0.1
    ),
    eligible = n_prop(
      p = 0.3,
      moe = 0.05,
      resp_rate = 0.85,
      eligibility_rate = 0.6,
      eligible_per_unit = 1.7,
      min_cases = 10,
      df = 30,
      deff = 2
    ),
    cases = n_prop(p = 0.02, moe = 0.02, min_cases = 30),
    mean = n_mean(var = 225, mean = 100, rmoe = 0.05, N = 5000),
    ratio = n_ratio(
      r = 0.5,
      cv_num = 1,
      cv_den = 0.8,
      component_cor = 0.3,
      moe = 0.05,
      resp_rate = 0.85
    )
  )
}

test_that("an achieved value never reads as its target or past it", {
  # Every size is solved so the achieved value is at most the target, and
  # the printed value must keep that side.
  grid <- expand.grid(
    p = c(0.1, 0.3, 0.5),
    moe = round(seq(0.02, 0.06, by = 0.001), 3L)
  )
  widened <- 0L
  for (i in seq_len(nrow(grid))) {
    s <- summary(n_prop(p = grid$p[i], moe = grid$moe[i]))
    line <- grep("^  moe ", capture.output(print(s)), value = TRUE)
    m <- regmatches(
      line,
      regexec("moe +([0-9.]+) at 95% \\(target ([0-9.]+)\\)", line)
    )[[1L]]
    expect_length(m, 3L)
    shown <- as.numeric(m[2L])
    achieved <- s$precision[["moe"]]
    expect_identical(as.numeric(m[3L]), grid$moe[i])
    if (achieved < grid$moe[i]) {
      expect_lt(shown, grid$moe[i])
    }
    expect_lte(abs(shown - achieved), 5e-4 * achieved)
    widened <- widened + (signif(achieved, 4L) == grid$moe[i])
  }
  # Coverage: the grid holds cases that four digits would print as equal.
  expect_gt(widened, 0L)
})

test_that("scalar prints and summaries fit 60 and 80 columns", {
  old <- options(width = 80)
  on.exit(options(old), add = TRUE)
  fits <- scalar_fixtures()
  for (w in c(60L, 80L)) {
    options(width = w)
    for (nm in names(fits)) {
      out <- c(print_lines(fits[[nm]]), print_lines(summary(fits[[nm]])))
      expect_lte(max(nchar(out)), w, label = paste(nm, w))
    }
  }
})

test_that("a scalar print gives the field count and the yield summary() has", {
  fits <- scalar_fixtures()
  for (nm in names(fits)) {
    out <- print_lines(fits[[nm]])
    s <- summary(fits[[nm]])$sizes
    # Rung 5: the summary's own sizes.
    expect_identical(printed_after(out, "^  n +"), s[["integer"]], info = nm)
    if (!is.na(s["respondents"])) {
      expect_identical(
        printed_after(out, "expected respondents +"),
        round(s[["respondents"]], 1L),
        info = nm
      )
    }
  }
})

test_that("an achieved value at its target prints as the target does", {
  fits <- list(
    prop = n_prop(prec_prop(p = 0.3, n = 29, N = 5000)),
    mean = n_mean(prec_mean(var = 4, n = 50)),
    ratio = n_ratio(prec_ratio(
      r = 0.5,
      cv_num = 1,
      cv_den = 0.8,
      component_cor = 0.3,
      n = 80
    ))
  )
  for (nm in names(fits)) {
    line <- grep(
      "\\(target ",
      capture.output(print(summary(fits[[nm]]))),
      value = TRUE
    )
    m <- regmatches(
      line,
      regexec("([0-9.]+) at 95% \\(target ([0-9.]+)\\)", line)
    )[[1L]]
    expect_identical(m[2L], m[3L], info = nm)
  }
})
