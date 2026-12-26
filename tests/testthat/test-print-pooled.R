## Console display of pooled and change sizes and of one-stage precision
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

pl_rows <- function(lines, label) {
  i <- grep(sprintf("^  %s {2,}", label), lines)
  if (length(i) == 0L) {
    return(character(0))
  }
  end <- i
  while (end < length(lines) && grepl("^ {4,}", lines[end + 1L])) {
    end <- end + 1L
  }
  paste(trimws(sub(sprintf("^  %s", label), "", lines[i:end])), collapse = " ")
}

pl_fits <- function() {
  list(
    pooled = n_pooled(
      p = 0.3,
      moe = 0.05,
      occasions = 4,
      overlap = 0.5,
      overlap_cor = 0.6,
      resp_rate = 0.9
    ),
    pooled_decay = n_pooled(
      r = 2,
      cv_num = 1,
      cv_den = 0.5,
      component_cor = 0.3,
      rmoe = 0.05,
      occasions = 6,
      overlap = 0.75,
      cor_decay = 0.8
    ),
    pooled_eligible = n_pooled(
      var = 100,
      mean = 20,
      cv = 0.02,
      occasions = 3,
      N = 5000,
      eligible_per_unit = 1.2
    ),
    change = n_change(
      p = c(0.3, 0.35),
      moe = 0.05,
      overlap = 0.5,
      overlap_cor = 0.6,
      resp_rate = 0.85
    ),
    change_pair = n_change(
      var = c(100, 120),
      change = 2,
      moe = 1.5,
      ratio = 1.5,
      overlap = 0.6,
      overlap_cor = 0.5
    ),
    change_eligible = n_change(
      r = c(2, 2.2),
      cv_num = 1,
      cv_den = 0.5,
      component_cor = 0.3,
      cv = 0.2,
      eligible_per_unit = 1.4,
      resp_rate = 0.8
    ),
    change_indep = n_change(
      p = c(0.3, 0.35),
      moe = 0.05,
      overlap = 0.5,
      overlap_cor = 0.6,
      N = 3000,
      overlap_draw = "independent"
    )
  )
}

test_that("every repeated-survey display fits 60 columns", {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- pl_fits()
  seen <- character(0)
  for (nm in names(fits)) {
    prec <- if (identical(fits[[nm]]$type, "pooled")) {
      prec_pooled
    } else {
      prec_change
    }
    for (out in list(
      capture.output(print(fits[[nm]])),
      capture.output(print(summary(fits[[nm]]))),
      capture.output(print(prec(fits[[nm]])))
    )) {
      expect_lte(max(nchar(out, type = "width")), 60L, label = nm)
    }
    seen <- c(seen, nm)
  }
  expect_setequal(
    seen,
    c(
      "pooled",
      "pooled_decay",
      "pooled_eligible",
      "change",
      "change_pair",
      "change_eligible",
      "change_indep"
    )
  )
})

test_that("the printed size and yield are the field size and its yield", {
  fits <- pl_fits()
  for (nm in names(fits)) {
    x <- fits[[nm]]
    out <- capture.output(print(x))
    field <- if (is.null(x$n_int)) {
      ceiling(x$continuous$n)
    } else {
      as.numeric(x$n_int)
    }
    if (length(field) == 1L) {
      expect_identical(
        pl_rows(out, "n per occasion"),
        format(field),
        label = nm
      )
    } else {
      expect_identical(
        pl_rows(out, "n"),
        paste(field, collapse = " then "),
        label = nm
      )
    }
    p <- x$params
    rate <- (p$resp_rate %||% 1) *
      (p$eligibility_rate %||% 1) *
      (p$eligible_per_unit %||% 1)
    label <- if (!is.null(p$eligible_per_unit)) {
      "eligible respondents"
    } else {
      "expected respondents"
    }
    if (rate == 1) {
      expect_length(pl_rows(out, label), 0L)
    } else {
      yield <- sprintf("%.1f", field * rate)
      expect_identical(
        pl_rows(out, label),
        if (length(yield) == 1L) {
          paste(yield, "per occasion")
        } else {
          paste(yield, collapse = " then ")
        },
        label = nm
      )
    }
  }
})

test_that("the covariance row states what the overlap does", {
  fits <- pl_fits()
  row <- function(x) pl_rows(capture.output(print(x)), "covariance")
  expect_identical(
    row(fits$pooled),
    "overlap = 0.5, overlap_cor = 0.6 at lag 1, shared out to lag 3"
  )
  p <- fits$pooled_decay$params
  expect_identical(
    row(fits$pooled_decay),
    sprintf(
      "overlap = 0.75, overlap_cor = 0.8 at lag 1, shared out to lag %d",
      max(which(p$overlap > 0))
    )
  )
  expect_identical(
    row(fits$pooled_eligible),
    "none (overlap x overlap_cor = 0)"
  )
  for (nm in c("change", "change_pair")) {
    p <- fits[[nm]]$params
    expect_identical(
      row(fits[[nm]]),
      sprintf(
        "overlap = %s, overlap_cor = %s, %.1f%% of the independent variance",
        format(p$overlap),
        format(p$overlap_cor),
        100 * p$overlap_share
      ),
      label = nm
    )
  }
  expect_match(row(fits$change_indep), ", independent draws$")
  expect_false(grepl("independent draws", row(fits$change)))
  ov <- design_overlap(c(1, 0, 1), max_lag = 1)
  x <- prec_pooled(
    var = 3.5,
    n = 2,
    N = 6,
    occasions = 2,
    overlap = ov,
    overlap_cor = 0.6
  )
  expect_identical(
    row(x),
    "overlap = 0 at every lag, overlap_cor = 0.6 at lag 1, disjoint cohorts"
  )
})

test_that("the assumptions name the inputs, occasions first", {
  fits <- pl_fits()
  row <- function(x) pl_rows(capture.output(print(x)), "assumptions")
  expect_identical(
    row(fits$pooled),
    "occasions = 4, p = 0.3, deff = 1, resp_rate = 0.9"
  )
  expect_identical(
    row(fits$pooled_decay),
    paste(
      "occasions = 6, r = 2, cv_num = 1, cv_den = 0.5,",
      "component_cor = 0.3, deff = 1, cor_decay = 0.8"
    )
  )
  expect_identical(
    row(fits$change_pair),
    "var = (100, 120), change = 2, deff = 1, ratio = 1.5"
  )
  expect_identical(
    row(fits$change_indep),
    "p = (0.3, 0.35), deff = 1, N = 3000"
  )
})

test_that("an assessment prints its precision from the object", {
  fits <- pl_fits()
  cases <- list(
    pooled_fit = prec_pooled(fits$pooled, solution = "continuous"),
    pooled_n = prec_pooled(p = 0.3, n = 200, occasions = 4),
    change_fit = prec_change(fits$change, solution = "continuous"),
    change_pair = prec_change(
      var = c(100, 120),
      change = 2,
      n = c(400, 600),
      overlap = 0.6,
      overlap_cor = 0.5
    ),
    prop = prec_prop(p = 0.3, n = 400, resp_rate = 0.8),
    mean = prec_mean(var = 100, n = 400, mean = 50),
    ratio = prec_ratio(
      r = 2,
      cv_num = 1,
      cv_den = 0.5,
      component_cor = 0.3,
      n = 300
    )
  )
  for (nm in names(cases)) {
    x <- cases[[nm]]
    out <- capture.output(print(x))
    level <- sprintf("at %s%%", format(100 * (1 - x$params$alpha)))
    expect_identical(pl_rows(out, "se"), .fmt_sig(x$se), label = nm)
    expect_identical(
      pl_rows(out, "moe"),
      paste(.fmt_sig(x$moe), level),
      label = nm
    )
    expect_identical(pl_rows(out, "cv"), .fmt_sig(x$cv), label = nm)
    expect_identical(
      pl_rows(out, "rmoe"),
      paste(.fmt_sig(x$rmoe), level),
      label = nm
    )
  }
  out <- capture.output(print(cases$pooled_fit))
  n <- cases$pooled_fit$params$n
  expect_false(n == floor(n))
  expect_identical(
    pl_rows(out, "n per occasion"),
    paste(.fmt_sig(n, 7L), "(continuous solution)")
  )
  expect_identical(
    pl_rows(capture.output(print(cases$change_pair)), "n"),
    "400 then 600"
  )
  expect_identical(
    pl_rows(capture.output(print(cases$prop)), "expected respondents"),
    "320.0"
  )
})

test_that("a one-stage assessment names a solved value and its cases", {
  x <- prec_mean(var = 100, n = 400, cv = 0.05)
  out <- capture.output(print(x))
  expect_identical(
    pl_rows(out, "mean"),
    paste(.fmt_sig(x$params$mean), "(solved)")
  )
  expect_false(grepl("mean =", pl_rows(out, "assumptions")))
  y <- prec_prop(p = 0.02, n = 900)
  expect_identical(
    pl_rows(capture.output(print(y)), "expected cases"),
    sprintf("%.1f", y$expected_cases)
  )
  z <- prec_prop(n_prop(
    p = 0.3,
    moe = 0.05,
    resp_rate = 0.8,
    eligible_per_unit = 1.3
  ))
  out <- capture.output(print(z))
  expect_identical(
    pl_rows(out, "eligible respondents"),
    sprintf("%.1f", z$params$n * 0.8 * 1.3)
  )
  expect_length(pl_rows(out, "expected respondents"), 0L)
  w <- prec_prop(p = 0.3, n = 400, method = "wilson", N = 5000, df = 40)
  expect_identical(
    pl_rows(capture.output(print(w)), "assumptions"),
    "p = 0.3, deff = 1, N = 5000, df = 40"
  )
})

test_that("the summary sizes are those of the summary object", {
  fits <- pl_fits()
  for (nm in names(fits)) {
    s <- summary(fits[[nm]])
    sizes <- if (identical(s$kind, "pooled")) as.list(s$sizes) else s$n
    out <- capture.output(print(s))
    both <- function(v) paste(v, collapse = " then ")
    expect_identical(pl_rows(out, "n"), both(format(sizes$integer)), label = nm)
    expect_identical(
      pl_rows(out, "continuous"),
      both(.fmt_sig(sizes$continuous, 7L)),
      label = nm
    )
    expect_match(
      pl_rows(out, "effective n"),
      paste0("^", both(sprintf("%.1f", sizes$effective)), " \\("),
      label = nm
    )
    if (!is.null(sizes$eligible)) {
      expect_identical(
        pl_rows(out, "eligible respondents"),
        both(sprintf("%.1f", sizes$eligible)),
        label = nm
      )
    }
  }
})

test_that("the effective size counts the eligible units the precision uses", {
  fits <- pl_fits()
  pooled <- summary(fits$pooled_eligible)
  direct <- prec_pooled(
    var = 100,
    mean = 20,
    n = 168,
    occasions = 3,
    N = 5000,
    eligible_per_unit = 1.2
  )
  expect_equal(direct$se, pooled$precision[["se"]], tolerance = 1e-12)
  expect_equal(pooled$sizes[["effective"]], 168 * 1.2, tolerance = 1e-12)
  expect_equal(pooled$sizes[["eligible"]], 168 * 1.2, tolerance = 1e-12)

  change <- summary(fits$change_eligible)
  field <- change$n$integer
  expect_equal(change$n$effective, field * 0.8 * 1.4, tolerance = 1e-12)
  expect_equal(change$n$eligible, field * 0.8 * 1.4, tolerance = 1e-12)
  oracle <- prec_change(
    r = c(2, 2.2),
    cv_num = 1,
    cv_den = 0.5,
    component_cor = 0.3,
    n = change$n$effective
  )
  expect_equal(oracle$se, change$precision[["se"]], tolerance = 1e-12)
})

test_that("change results print both occasion populations", {
  fit <- n_change(var = 1, moe = 0.4, N = c(200, 300))
  expect_output(print(fit), "N = (200, 300)", fixed = TRUE)
  expect_output(print(prec_change(fit)), "N = (200, 300)", fixed = TRUE)
})

test_that("independent draws report the retained share at zero correlation", {
  fit <- n_change(
    var = 1,
    moe = 0.25,
    N = 100,
    overlap = 0.5,
    overlap_draw = "independent"
  )
  expect_output(print(fit), "overlap = 0.5", fixed = TRUE)
})
