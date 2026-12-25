## Console display of two-phase designs and their assessments
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

tp_row <- function(lines, label) {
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

tp_table <- function(lines, title) {
  i <- which(lines == title)
  if (length(i) == 0L) {
    return(NULL)
  }
  end <- i + 1L
  while (end < length(lines) && nzchar(lines[end + 1L])) {
    end <- end + 1L
  }
  utils::read.table(
    text = gsub(
      "take all",
      "take_all",
      gsub("expected resp\\.", "expected_resp", lines[(i + 1L):end])
    ),
    header = TRUE,
    sep = "",
    fill = TRUE,
    colClasses = "character",
    check.names = FALSE
  )
}

tp_print <- function(x) {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  capture.output(print(x))
}

tp_frame <- function() {
  data.frame(
    stratum = c("A", "B", "C", "D"),
    share = c(0.35, 0.25, 0.25, 0.15),
    sd = c(12, 25, 8, 40),
    mean = c(40, 70, 35, 90),
    unit_cost = c(20, 50, 10, 90)
  )
}

tp_fits <- function() {
  frame <- tp_frame()
  rates <- transform(frame, resp_rate = c(0.8, 0.7, 0.9, 0.6))
  limit <- n_twophase(frame, phase1_cost = 1, budget = 50000)
  limit$search <- list(
    status = "limit",
    limit = "node",
    gap = 0.0021
  )
  list(
    budget = n_twophase(frame, phase1_cost = 1, budget = 50000),
    rates = n_twophase(
      rates,
      phase1_cost = 1,
      cv = 0.02,
      resp_rate = 0.9,
      phase1_deff = 1.3,
      single_deff = 1.5,
      fixed_cost = 2000
    ),
    bounds = n_twophase(
      frame,
      phase1_cost = 1,
      budget = 50000,
      min_n_stratum = c(30, NA, NA, NA),
      max_n_stratum = c(NA, NA, NA, 40)
    ),
    assured = suppressWarnings(n_twophase(
      data.frame(
        share = c(0.5, 0.5),
        mean = c(50, 60),
        sd = c(10, 12),
        resp_rate = c(0.5, 1)
      ),
      phase1_cost = 1,
      budget = 300,
      max_n_stratum = c(20, NA),
      assurance = 0.95
    )),
    screening = n_twophase(
      data.frame(share = c(0.08, 0.92), mean = c(80, 40), sd = c(25, 10)),
      phase1_cost = 1,
      budget = 700,
      min_n_stratum = c(40, NA),
      screening_assurance = 0.95
    ),
    infeasible = n_twophase(
      data.frame(
        stratum = c("a", "b"),
        share = c(0.5, 0.5),
        sd = c(2, 5),
        mean = c(35, 12),
        unit_cost = c(1, 7),
        take_all = c(FALSE, TRUE)
      ),
      phase1_cost = 0.5,
      budget = 60,
      n_phase1 = 20,
      resp_rate = 0.72
    ),
    limit = limit
  )
}

test_that("the print reads every count off the fielded design", {
  skip_on_cran()
  seen <- character(0)
  for (nm in names(fits <- tp_fits())) {
    x <- fits[[nm]]
    out <- tp_print(x)
    o <- x
    expect_lte(max(nchar(out)), 60L)
    expect_identical(tp_row(out, "n_phase1"), format(o$n[["n_phase1"]]))
    expect_identical(tp_row(out, "n_phase2"), format(o$n[["n_phase2"]]))
    expect_identical(tp_row(out, "cost"), format(round(o$cost)))
    expect_identical(sum(o$detail$.n_issued), unname(o$n[["n_phase2"]]))
    st <- tp_table(out, "Strata")
    expect_identical(as.numeric(st$n), o$detail$.n_issued, info = nm)
    if (is.null(x$detail[["n_classified"]])) {
      ## The whole take over the expected issued phase-1 units.
      expected <- o$detail$.n_issued / (x$detail$share * o$n[["n_phase1"]])
      expect_equal(as.numeric(st$nu), signif(expected, 4), info = nm)
    }
    resp <- x$detail$resp_rate
    if (any(resp < 1) || x$params$resp_rate < 1) {
      yield <- tp_row(out, "expected respondents")
      expect_identical(
        yield,
        sprintf(
          "%.1f in phase 1, %.1f in phase 2",
          o$n[["n_phase1"]] * x$params$resp_rate,
          sum(o$detail$.n_issued * resp)
        ),
        info = nm
      )
      seen <- c(seen, "yield")
    }
    if (any(resp < 1)) {
      expect_equal(
        as.numeric(st$expected_resp),
        round(o$detail$.n_issued * resp, 1),
        info = nm
      )
    }
    seen <- c(
      seen,
      if (!is.null(st$bound)) "bound",
      if (!is.null(st$take_all)) "take_all"
    )
  }
  expect_setequal(unique(seen), c("yield", "bound", "take_all"))
})

test_that("the cv is printed next to its target with the digits that distinguish them", {
  x <- tp_fits()$rates
  out <- tp_print(x)
  cv <- x$cv
  shown <- tp_row(out, "cv")
  expect_match(shown, " \\(target 0\\.02\\)$")
  value <- as.numeric(sub(" .*$", "", shown))
  expect_identical(value < 0.02, cv < 0.02)
  expect_false(value == 0.02)
  expect_equal(value, cv, tolerance = 1e-6)
  expect_identical(
    tp_row(tp_print(tp_fits()$budget), "cv"),
    .fmt_sig(tp_fits()$budget$cv)
  )
})

test_that("conditional rows appear exactly when their condition is met", {
  skip_on_cran()
  fits <- tp_fits()
  rows <- function(nm) {
    out <- tp_print(fits[[nm]])
    sub("^  ([a-z_ ]+?) {2,}.*$", "\\1", grep("^  [a-z]", out, value = TRUE))
  }
  expect_true("bounds" %in% rows("bounds"))
  expect_identical(
    tp_row(tp_print(fits$bounds), "bounds"),
    "1 active (1 upper)"
  )
  expect_false("bounds" %in% rows("budget"))
  expect_true("assurance" %in% rows("assured"))
  expect_false("assurance" %in% rows("budget"))
  expect_true("screening" %in% rows("screening"))
  expect_false("screening" %in% rows("assured"))
  expect_true("search" %in% rows("limit"))
  expect_false("search" %in% rows("budget"))
  expect_true("continuous" %in% rows("infeasible"))
  expect_false("continuous" %in% rows("budget"))

  o <- fits$assured
  expect_identical(
    tp_row(tp_print(fits$assured), "assurance"),
    sprintf(
      "0.95: issue n_phase1 = %d, n_phase2 = %d, cost %d, beyond the available capacity",
      o$assured_phase1,
      sum(o$assured),
      round(o$assured_cost)
    )
  )
  s <- fits$screening$screening
  expect_identical(
    tp_row(tp_print(fits$screening), "screening"),
    sprintf(
      "minimum n_phase1 = %d (%s), familywise lower bound %s",
      s$n_phase1_min,
      s$model,
      .fmt_prob(s$familywise_lower)
    )
  )
  expect_identical(
    tp_row(tp_print(fits$limit), "search"),
    "stopped at the node limit, gap 0.21% to a bound"
  )
})

test_that("the single-phase row gives the whole comparator and its verdict", {
  skip_on_cran()
  fits <- tp_fits()
  for (nm in c("budget", "rates", "bounds")) {
    s <- fits[[nm]]$single_phase
    row <- tp_row(tp_print(fits[[nm]]), "single phase")
    expect_match(row, sprintf("^n = %d at cv ", s$n), info = nm)
    expect_match(
      row,
      if (s$better) "better here, skip phase 1$" else "two-phase wins$",
      info = nm
    )
  }
  expect_setequal(
    vapply(fits[c("bounds", "rates")], function(x) x$single_phase$better, NA),
    c(TRUE, FALSE)
  )
})

test_that("the summary shows the field design next to the continuous solution", {
  skip_on_cran()
  for (x in tp_fits()[c("rates", "bounds", "infeasible")]) {
    out <- tp_print(summary(x))
    expect_lte(max(nchar(out)), 60L)
    d <- tp_table(out, "Integer and continuous solutions")
    expect_identical(d$design, c("n_phase1", "n_phase2", "cv", "cost"))
    expect_equal(as.numeric(d$integer[1:2]), unname(x$n))
    expect_equal(as.numeric(d$integer[4]), round(x$cost))
    infeasible <- identical(x$continuous$status, "infeasible")
    expect_identical(is.null(d$continuous), infeasible)
    if (!infeasible) {
      expect_equal(
        as.numeric(d$continuous[1:2]),
        signif(unname(x$continuous$n), 7)
      )
      expect_equal(as.numeric(d$continuous[4]), signif(x$continuous$cost, 7))
    }
    st <- tp_table(out, "Strata")
    ## An infeasible continuous solution has no rates or issues to show.
    if (infeasible) {
      expect_null(st$continuous)
      expect_null(st$nu)
    } else {
      expect_equal(
        as.numeric(st$continuous),
        signif(x$continuous$detail$.n_issued, 6)
      )
      expect_equal(as.numeric(st$nu), signif(x$continuous$detail$.nu, 4))
    }
    s <- x$single_phase
    expect_identical(
      tp_row(out, "n"),
      sprintf("%d (continuous %s)", s$n, .fmt_sig(s$continuous$n, 7L))
    )
  }
  rates <- tp_fits()$rates
  d <- tp_table(tp_print(summary(rates)), "Integer and continuous solutions")
  expect_identical(d$integer[3], .fmt_versus(rates$cv, 0.02))
  expect_false(as.numeric(d$integer[3]) == 0.02)
  loose <- n_twophase(
    tp_frame(),
    phase1_cost = 1,
    budget = 50000,
    max_n_stratum = c(NA, NA, NA, 1000)
  )
  expect_length(tp_row(tp_print(loose), "bounds"), 0L)
  expect_false("bound" %in% names(tp_table(tp_print(loose), "Strata")))
  out <- tp_print(summary(tp_fits()$bounds))
  i <- which(out == "Strata, continued")
  expect_identical(
    out[i + 1:5],
    c(
      "stratum  lower  upper  bound",
      "A           30",
      "B",
      "C",
      "D                  40  upper"
    )
  )
})

test_that("a two-phase assessment prints both phases as evaluated", {
  skip_on_cran()
  fits <- tp_fits()
  pr <- prec_twophase(fits$rates)
  out <- tp_print(pr)
  expect_lte(max(nchar(out)), 60L)
  expect_identical(
    tp_row(out, "n_phase1"),
    sprintf("%s (integer solution)", .fmt_sig(pr$params$n_phase1, 7L))
  )
  expect_identical(
    tp_row(out, "n_phase2"),
    .fmt_sig(sum(pr$detail$.n_issued), 7L)
  )
  expect_identical(
    tp_row(out, "expected respondents"),
    sprintf(
      "%.1f in phase 1, %.1f in phase 2",
      pr$params$n_phase1 * 0.9,
      sum(pr$detail$.n_resp)
    )
  )
  expect_identical(tp_row(out, "se"), .fmt_sig(pr$se))
  expect_identical(tp_row(out, "cv"), .fmt_sig(pr$cv))
  expect_match(tp_row(out, "moe"), sprintf("^%s at 95%%$", .fmt_sig(pr$moe)))
  expect_match(tp_row(out, "assumptions"), "phase1_deff = 1.3", fixed = TRUE)
})
