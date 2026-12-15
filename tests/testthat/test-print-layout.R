## Shared console layout: narrow widths, user labels and empty columns

test_that("a value goes under its label when fewer than 20 columns remain", {
  rows <- list(
    n = "606",
    `expected respondents` = "484.8",
    assumptions = c("p = 0.3", "deff = 1.5", "resp_rate = 0.8")
  )
  wide <- .block_lines(rows, width = 60L)
  expect_identical(wide[1L], "  n                     606")
  narrow <- .block_lines(rows, width = 40L)
  expect_true(all(nchar(narrow) <= 40L))
  expect_identical(
    narrow[1:4],
    c("  n", "      606", "  expected respondents", "      484.8")
  )
  expect_identical(
    paste(trimws(narrow[6:length(narrow)]), collapse = " "),
    "p = 0.3, deff = 1.5, resp_rate = 0.8"
  )
})

test_that("every block row of a print fits 40 columns", {
  old <- options(width = 40)
  on.exit(options(old), add = TRUE)
  fits <- list(
    n_prop(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.8),
    power_prop(p1 = 0.3, p2 = 0.25, n = 500, power = NULL),
    n_pooled(
      p = 0.3,
      moe = 0.05,
      occasions = 4,
      overlap = 0.5,
      overlap_cor = 0.6
    )
  )
  for (x in fits) {
    out <- capture.output(print(x))
    rows <- out[startsWith(out, "  ")]
    expect_gt(length(rows), 3L)
    expect_true(all(nchar(rows) <= 40L))
    expect_true(all(nchar(out) <= 60L))
  }
})

test_that("user labels are kept whole and control characters are escaped", {
  expect_identical(
    .summary_label(c("household_income_urban", "tab\there", "new\nline", NA)),
    c("household_income_urban", "tab\\there", "new\\nline", NA)
  )
  ind <- data.frame(
    name = c("household_income_urban", "household_income_rural"),
    p = c(0.3, 0.4),
    moe = c(0.05, 0.04)
  )
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  out <- capture.output(print(summary(n_multi(ind))))
  expect_true(any(grepl("^household_income_urban ", out)))
  expect_true(any(grepl("^household_income_rural ", out)))

  fr <- data.frame(
    stratum = c("North\tEast", "South\nWest"),
    N = c(5000, 8000),
    sd = c(10, 12)
  )
  out <- capture.output(print(summary(n_alloc(fr, n = 400))))
  expect_true(any(startsWith(out, "North\\tEast ")))
  expect_true(any(startsWith(out, "South\\nWest ")))
  expect_false(any(out == "West"))
  expect_identical(
    .block_lines(list(`take all` = c("North\tEast", "South\nWest")), 60L),
    "  take all  North\\tEast, South\\nWest"
  )
})

test_that("printable Unicode is kept and its columns align", {
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]))
  fr <- data.frame(
    stratum = c("Région de Kayes", "東京都", "Bamako"),
    N = c(5000, 8000, 3000),
    sd = c(10, 12, 8)
  )
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  out <- capture.output(print(summary(n_alloc(fr, n = 400))))
  i <- which(out == "Allocation") + 1:4
  expect_identical(substr(out[i[2]], 1, 15), "Région de Kayes")
  expect_length(unique(nchar(out[i], type = "width")), 1L)
})

test_that("long labels are cut in the middle only when a table is too wide", {
  long <- paste(rep("indicator", 5), collapse = "_")
  expect_identical(
    .middle_cut(c("household_income_urban", long, NA)),
    c("household_income_urban", "indicator_in...indicator", NA)
  )
  narrow <- data.frame(name = c("household_income_urban", "b"), n = c("1", "2"))
  expect_identical(.fit_labels(narrow, 60L), narrow)
  df <- data.frame(
    name = c(long, "spend"),
    target = "moe 0.05",
    field = "0.04981"
  )
  expect_identical(
    .fit_labels(df, 60L)$name,
    c("indicator_in...indicator", "spend")
  )
  expect_identical(.fit_labels(df, 120L), df)
  twins <- c(
    paste0("indicator_", strrep("a", 20), "_indicator"),
    paste0("indicator_", strrep("b", 20), "_indicator")
  )
  df$name <- twins
  expect_identical(.fit_labels(df, 60L)$name, twins)
})

test_that("a key column too wide to split gives one table", {
  twins <- paste0(
    "stratum_",
    strrep("a", 15),
    c("x", "y"),
    strrep("a", 15),
    "_stratum"
  )
  df <- data.frame(
    stratum = twins,
    N = "5000",
    continuous = "105.9",
    n = "106",
    weight = "47.17",
    cost = "106"
  )
  out <- .split_table("Allocation", df, "stratum", 20L, "as.data.frame()")
  expect_identical(sum(startsWith(out, "Allocation")), 1L)
  expect_true(all(twins %in% substr(out, 1, nchar(twins[1L]))))
  df$stratum <- "North"
  df$extra_1 <- "123456789"
  df$extra_2 <- "123456789"
  df$extra_3 <- "123456789"
  out <- .split_table("Allocation", df, "stratum", 20L, "as.data.frame()")
  expect_identical(out[out == "Allocation, continued"], "Allocation, continued")
  expect_true(all(nchar(out) <= 60L))
})

test_that("a stratum precision table without a mean has no cv column", {
  fr <- data.frame(stratum = c("A", "B"), N = c(500, 800), sd = c(3, 4))
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  out <- capture.output(print(summary(n_alloc(fr, n = 100))))
  header <- out[which(out == "Precision by stratum") + 1L]
  expect_identical(
    strsplit(header, " +")[[1L]],
    c("stratum", "se", "moe", "share")
  )
  expect_false(any(grepl("\\bNA\\b", out)))
  fr$mean <- c(10, 12)
  out <- capture.output(print(summary(n_alloc(fr, n = 100))))
  header <- out[which(out == "Precision by stratum") + 1L]
  expect_identical(
    strsplit(header, " +")[[1L]],
    c("stratum", "se", "moe", "rmoe", "cv", "share")
  )
})

test_that("a probability inside (0, 1) never prints as a bound", {
  e <- .Machine$double.eps
  for (v in c(1 - e, 1 - 1e-12, 0.9999999, e, 1e-12)) {
    for (s in c(.fmt_input(v), .fmt_prob(v), .fmt_prob(v, "%.4g"))) {
      expect_false(as.numeric(s) %in% c(0, 1))
      expect_equal(as.numeric(s), v, tolerance = 1e-15 * max(v, 1))
    }
  }
  expect_identical(.fmt_input(1 - e), "0.9999999999999998")
  expect_identical(.fmt_input(c(0.3, 1, 0, 2.5)), c("0.3", "1", "0", "2.5"))
  expect_identical(.fmt_prob(0.25), "0.25")
  out <- capture.output(print(n_prop(p = 1 - e, moe = 0.05)))
  expect_match(out[length(out)], "p = 0.9999999999999998,", fixed = TRUE)
  out <- capture.output(print(n_pooled(p = 1 - e, moe = 0.05, occasions = 2)))
  expect_match(out[length(out)], "p = 0.9999999999999998,", fixed = TRUE)
  s <- capture.output(print(summary(n_prop(
    p = 0.3,
    moe = 0.05,
    resp_rate = 0.9999999
  ))))
  expect_true(any(grepl("resp_rate +0.9999999$", s)))
  out <- capture.output(print(power_prop(
    p1 = 0.3,
    p2 = 0.2,
    power = 1 - 1e-12
  )))
  expect_match(
    row <- grep("^  power", out, value = TRUE),
    "(target 0.999999999999)",
    fixed = TRUE
  )
})

test_that("a fit read back under changed inputs is not labeled its optimum", {
  x <- n_prop(p = 0.3, moe = 0.05)
  same <- capture.output(print(prec_prop(x, solution = "continuous")))
  changed <- capture.output(print(prec_prop(
    x,
    deff = 2,
    solution = "continuous"
  )))
  expect_match(same[2L], "(continuous solution)", fixed = TRUE)
  expect_false(any(grepl("optimum", changed)))
  expect_match(
    paste(changed, collapse = " "),
    "(continuous, from the original fit)",
    fixed = FALSE
  )
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(500, 800),
    sd = c(3, 4),
    mean = 10
  )
  f <- n_alloc(fr, cv = 0.02)
  expect_identical(
    summary(prec_alloc(f, deff = 2, solution = "continuous"))$basis,
    "continuous allocation from the original fit"
  )
  expect_identical(
    summary(prec_alloc(f, deff = 2))$basis,
    "integer allocation from the original fit"
  )
  expect_identical(summary(prec_alloc(f))$basis, "integer solution")
  expect_identical(
    summary(prec_alloc(f, n = f$integer$detail$.n, deff = 2))$basis,
    "supplied allocation"
  )
})

## A count of one takes the singular noun, at every header and note that
## counts indicators, domains or strata. Each case is checked at one and
## at two, and the set of cases reached is pinned.
test_that("a count of one is printed with a singular noun", {
  checked <- character(0)
  shows <- function(label, make, k, text) {
    x <- make(k)
    out <- c(
      capture.output(print(x)),
      capture.output(print(summary(x)))
    )
    expect_true(any(grepl(text, out, fixed = TRUE)), info = label)
    expect_false(
      any(grepl("\\b1 (indicators|domains|strata)\\b", out)),
      info = label
    )
    checked <<- union(checked, label)
  }
  for (k in 1:2) {
    one <- k == 1L
    ind <- function(k) {
      data.frame(name = letters[seq_len(k)], p = 0.3, moe = 0.05, n = 400)
    }
    dom <- function(k) {
      data.frame(
        name = "y",
        region = letters[seq_len(k)],
        p = 0.3,
        moe = 0.05,
        n = 400
      )
    }
    nouns <- function(s, p) sprintf("%d %s", k, if (one) s else p)
    shows(
      "n_multi indicators",
      function(k) n_multi(ind(k)[-4]),
      k,
      nouns("indicator", "indicators")
    )
    shows(
      "n_multi domains",
      function(k) {
        n_multi(dom(k)[-5], domains = "region")
      },
      k,
      nouns("domain", "domains")
    )
    shows(
      "prec_multi indicators",
      function(k) prec_multi(ind(k)[-3]),
      k,
      nouns("indicator", "indicators")
    )
    shows(
      "prec_multi domains",
      function(k) {
        prec_multi(dom(k)[-4], domains = "region")
      },
      k,
      nouns("domain", "domains")
    )

    cl <- function(k) {
      data.frame(
        name = "y",
        region = letters[seq_len(k)],
        p = 0.3,
        cv = 0.1,
        icc_1 = 0.05
      )
    }
    shows(
      "n_cluster domains",
      function(k) {
        n_cluster(cl(k), stage_cost = c(500, 50), domains = "region")
      },
      k,
      nouns("domain", "domains")
    )
    shows(
      "prec_cluster domains",
      function(k) {
        prec_cluster(n_cluster(
          cl(k),
          stage_cost = c(500, 50),
          domains = "region"
        ))
      },
      k,
      nouns("domain", "domains")
    )
    shows(
      "prec_cluster indicators",
      function(k) {
        x <- cl(k)[-2]
        x$name <- letters[seq_len(k)]
        prec_cluster(n_cluster(x, stage_cost = c(500, 50)))
      },
      k,
      nouns("indicator", "indicators")
    )

    st <- function(k) {
      data.frame(stratum = LETTERS[seq_len(k)], N = 1000, sd = 10, mean = 50)
    }
    shows(
      "n_alloc bounds",
      function(k) {
        n_alloc(st(k), n = 100 * k, min_n_stratum = 100)
      },
      k,
      sprintf("of %s at", nouns("stratum", "strata"))
    )
    shows(
      "design_effect strata",
      function(k) {
        design_effect(n_alloc(st(k), n = 100 * k))
      },
      k,
      nouns("stratum", "strata")
    )
    shows(
      "varcomp strata",
      function(k) {
        fr <- data.frame(
          strat = rep(seq_len(k), each = 200),
          psu = rep(seq_len(20 * k), each = 10),
          y = sin(seq_len(200 * k)) + rep(cos(seq_len(20 * k)), each = 10)
        )
        varcomp(y ~ psu, data = fr, strata = ~strat)
      },
      k,
      nouns("stratum", "strata")
    )
  }
  expect_setequal(
    checked,
    c(
      "n_multi indicators",
      "n_multi domains",
      "prec_multi indicators",
      "prec_multi domains",
      "n_cluster domains",
      "prec_cluster domains",
      "prec_cluster indicators",
      "n_alloc bounds",
      "design_effect strata",
      "varcomp strata"
    )
  )
})

## Two layout helpers on a missing value

## .fmt_versus() compared a missing value with its target inside a while
## condition and stopped. .is_figure() read an "NA" or "Inf" cell of a
## numeric column as text, so the column was aligned left. No print was
## found to reach either, so both are checked on the helpers.
test_that("the layout helpers read a missing or infinite value as a number", {
  expect_identical(.fmt_versus(NA_real_, 0.05), "NA")
  expect_identical(.fmt_versus(Inf, 0.05), "Inf")
  expect_identical(.fmt_versus(0.049999, 0.05), "0.049999")
  expect_true(.is_figure(c("1.2", "NA", "3")))
  expect_true(.is_figure(c("1.2", "Inf", "-Inf", "4%")))
  expect_false(.is_figure(c("1.2", "abc")))
})
