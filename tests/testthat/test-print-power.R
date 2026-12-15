## Console display of power analyses
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

pw_rows <- function(lines, label) {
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

pw_fits <- function() {
  list(
    prop_n = power_prop(p1 = 0.3, p2 = 0.25, power = 0.8, resp_rate = 0.85),
    prop_ratio = power_prop(
      p1 = 0.3,
      p2 = 0.25,
      power = 0.8,
      ratio = 2,
      eligible_per_unit = 1.3
    ),
    prop_mde = power_prop(p1 = 0.3, n = 500),
    prop_power = power_prop(
      p1 = 0.3,
      p2 = 0.25,
      n = 500.5,
      power = NULL,
      alternative = "one.sided",
      method = "arcsine"
    ),
    mean_overlap = power_mean(
      effect = 5,
      var = 100,
      power = 0.9,
      overlap = 0.5,
      overlap_cor = 0.7
    ),
    mean_indep = power_mean(
      var = 100,
      effect = 4,
      N = 400,
      overlap = 0.5,
      overlap_cor = 0.8,
      overlap_draw = "independent"
    ),
    did_prop = power_did(
      treat = c(0.3, 0.4),
      control = c(0.3, 0.32),
      outcome = "prop",
      power = 0.8,
      deff = 1.5
    ),
    did_mean = power_did(
      treat = c(10, 15),
      control = c(10, 11),
      outcome = "mean",
      var = 100,
      n = 300,
      power = NULL
    ),
    did_ratio = power_did(
      treat = c(0.3, 0.4),
      control = c(0.3, 0.32),
      outcome = "prop",
      power = 0.8,
      ratio = 1.5,
      resp_rate = 0.8
    )
  )
}

test_that("every power display fits 60 columns", {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- pw_fits()
  seen <- character(0)
  for (nm in names(fits)) {
    out <- capture.output(print(fits[[nm]]))
    expect_lte(max(nchar(out, type = "width")), 60L, label = nm)
    expect_identical(capture.output(print(summary(fits[[nm]]))), out)
    seen <- c(seen, nm)
  }
  expect_setequal(
    seen,
    c(
      "prop_n",
      "prop_ratio",
      "prop_mde",
      "prop_power",
      "mean_overlap",
      "mean_indep",
      "did_prop",
      "did_mean",
      "did_ratio"
    )
  )
})

test_that("the printed sizes are the fielded sizes, or the sizes given", {
  fits <- pw_fits()
  for (nm in names(fits)) {
    x <- fits[[nm]]
    out <- capture.output(print(x))
    n <- if (identical(x$solved, "n")) x$integer$n else x$params$n
    did <- startsWith(x$type, "did")
    if (length(n) == 1L) {
      label <- if (did) "n per arm per wave" else "n per group"
      expect_identical(pw_rows(out, label), .fmt_evaluated(n), label = nm)
    } else {
      labels <- if (did) c("n_treat", "n_control") else c("n1", "n2")
      expect_identical(pw_rows(out, labels[1L]), format(n[1L]), label = nm)
      expect_identical(pw_rows(out, labels[2L]), format(n[2L]), label = nm)
      expect_identical(pw_rows(out, "total n"), format(sum(n)), label = nm)
    }
  }
  expect_identical(
    pw_rows(capture.output(print(fits$prop_power)), "n per group"),
    "500.5"
  )
})

test_that("the yield is the fielded size times the rates", {
  fits <- pw_fits()
  expect_identical(
    pw_rows(capture.output(print(fits$prop_n)), "expected respondents"),
    sprintf("%.1f per group", fits$prop_n$integer$n * 0.85)
  )
  expect_identical(
    pw_rows(capture.output(print(fits$prop_ratio)), "eligible respondents"),
    sprintf("%.1f in total", sum(fits$prop_ratio$integer$n) * 1.3)
  )
  expect_identical(
    pw_rows(capture.output(print(fits$did_ratio)), "expected respondents"),
    sprintf("%.1f in total", sum(fits$did_ratio$integer$n) * 0.8)
  )
  expect_length(
    pw_rows(capture.output(print(fits$mean_overlap)), "expected respondents"),
    0L
  )
})

test_that("power and effect report which one was solved", {
  fits <- pw_fits()
  for (nm in c("prop_n", "prop_ratio", "mean_overlap", "did_prop")) {
    x <- fits[[nm]]
    expect_identical(
      pw_rows(capture.output(print(x)), "power"),
      sprintf(
        "%s (target %s)",
        .fmt_versus(x$integer$power, x$params$power),
        format(x$params$power)
      ),
      label = nm
    )
  }
  x <- fits$prop_power
  expect_identical(
    pw_rows(capture.output(print(x)), "power"),
    .fmt_sig(x$power)
  )
  x <- fits$prop_mde
  out <- capture.output(print(x))
  expect_identical(pw_rows(out, "power"), "0.8")
  expect_identical(
    pw_rows(out, "effect"),
    sprintf(
      "%s (minimum detectable), p2 = %s",
      .fmt_sig(x$effect),
      .fmt_sig(x$params$p2)
    )
  )
  expect_false(grepl("p2 =", pw_rows(out, "assumptions")))
  expect_identical(pw_rows(capture.output(print(fits$did_mean)), "effect"), "4")
})

test_that("the assumptions name the inputs", {
  fits <- pw_fits()
  row <- function(x) pw_rows(capture.output(print(x)), "assumptions")
  expect_identical(
    row(fits$prop_n),
    "p1 = 0.3, p2 = 0.25, alpha = 0.05, deff = 1, resp_rate = 0.85"
  )
  expect_identical(
    row(fits$prop_power),
    paste(
      "p1 = 0.3, p2 = 0.25, alpha = 0.05, deff = 1,",
      "alternative = one.sided, method = arcsine"
    )
  )
  expect_identical(
    row(fits$mean_indep),
    paste(
      "var = 100, alpha = 0.05, deff = 1, overlap = 0.5,",
      "overlap_cor = 0.8, overlap_draw = independent, N = 400"
    )
  )
  expect_match(row(fits$mean_overlap), "overlap = 0.5, overlap_cor = 0.7$")
  expect_identical(
    row(fits$did_mean),
    "treat = (10, 15), control = (10, 11), var = 100, alpha = 0.05, deff = 1"
  )
  expect_match(row(fits$did_ratio), "ratio = 1.5$")
  expect_false(grepl("ratio", row(fits$prop_n)))
})

## A frame size per group

## print() tested a scalar condition on N, so a power_did() fit with one
## frame size per group failed to print.
test_that("a power fit with a frame size per group prints", {
  fit <- power_did(
    treat = c(50, 55),
    control = c(50, 50),
    sd = 20,
    n = c(133, 270),
    power = NULL,
    N = c(200, 1000),
    overlap = 0.5,
    overlap_cor = 0.5
  )
  expect_match(
    paste(capture.output(print(fit)), collapse = "\n"),
    "N = (200, 1000)",
    fixed = TRUE
  )
})
