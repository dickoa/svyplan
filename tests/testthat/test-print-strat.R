## Console display of stratified allocations and their assessments
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

strat_rows <- function(lines, label) {
  hit <- grep(sprintf("^  %s {2,}", label), lines, value = TRUE)
  sub(sprintf("^  %s +", label), "", hit)
}

strat_number <- function(lines, label) {
  as.numeric(sub("^([-0-9.e+]+).*$", "\\1", strat_rows(lines, label)))
}

strat_table <- function(lines, title) {
  start <- which(lines == title)
  if (length(start) == 0L) {
    return(character(0))
  }
  end <- which(lines == "" & seq_along(lines) > start)
  end <- if (length(end)) end[1L] - 1L else length(lines)
  lines[(start + 1L):end]
}

strat_fits <- function() {
  frame <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55),
    unit_cost = c(1, 1.5, 1)
  )
  frame_domains <- data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = c(55, 48, 58, 50)
  )
  frame_cluster <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  list(
    budget = n_alloc(
      transform(frame, take_all = c(FALSE, FALSE, TRUE)),
      budget = 3500,
      alloc = "optimal",
      min_n_stratum = 40
    ),
    capped = n_alloc(frame, n = 600, max_n_stratum = c(B = 200)),
    unspent = n_alloc(
      frame,
      budget = 2000,
      alloc = "optimal",
      max_n_stratum = c(A = 300, B = 300, C = 300)
    ),
    domains = n_alloc(
      frame_domains,
      domains = "province",
      cv = 0.04,
      alloc = "power",
      alloc_q = 0.3
    ),
    sizes = n_alloc(
      data.frame(stratum = c("A", "B", "C"), N = c(4e5, 1e5, 2.5e4)),
      n = 60,
      alloc = "power",
      alloc_q = 0.25,
      min_n_stratum = 15
    ),
    cluster = n_alloc(frame_cluster, cv = 0.05),
    three = n_alloc(
      transform(frame_cluster, icc_2 = 0.1, cost_3 = 5),
      cv = 0.05,
      alloc = "optimal"
    ),
    rates = n_alloc(
      transform(frame, resp_rate = c(0.9, 0.8, 0.7)),
      moe = 1.2,
      deff = 1.4,
      df = 30
    ),
    eligible = n_alloc(
      frame,
      cv = 0.03,
      eligibility_rate = 0.6,
      eligible_per_unit = 1.5,
      resp_rate = 0.9
    )
  )
}

test_that("stratified prints and summaries fit 60 columns at width 60", {
  skip_on_cran()
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- strat_fits()
  shown <- character(0)
  for (nm in names(fits)) {
    x <- fits[[nm]]
    objs <- list(x, summary(x))
    if (nm != "sizes") {
      objs <- c(objs, list(prec_alloc(x), summary(prec_alloc(x))))
    }
    for (obj in objs) {
      out <- capture.output(print(obj))
      expect_true(all(nchar(out) <= 60L), label = nm)
    }
    shown <- c(shown, nm)
  }
  expect_setequal(shown, names(fits))
})

test_that("the print reports the field design the object stores", {
  skip_on_cran()
  fits <- strat_fits()
  checked <- character(0)
  for (nm in names(fits)) {
    x <- fits[[nm]]
    out <- capture.output(print(x))
    op <- x
    expect_identical(strat_number(out, "n"), as.numeric(op$n), label = nm)
    given <- any(grepl("cost", names(x$params$frame))) ||
      !is.null(x$params$budget)
    expect_identical(
      strat_rows(out, "cost"),
      if (given) .fmt_amount(op$cost) else character(0),
      label = nm
    )
    if (".n_1" %in% names(x$detail)) {
      expect_identical(
        strat_number(out, "n_1"),
        as.numeric(sum(x$detail$.n_1)),
        label = nm
      )
    } else {
      expect_length(strat_rows(out, "n_1"), 0L)
    }
    if (!is.na(op$cv)) {
      metric <- if (x$params$mode %in% c("moe", "cv")) x$params$mode else "cv"
      expect_equal(strat_number(out, metric), op[[metric]], tolerance = 1e-3)
    }
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(fits))
})

test_that("expected respondents use the field design and every rate", {
  fits <- strat_fits()
  x <- fits$eligible
  out <- capture.output(print(x))
  want <- sum(x$detail$.n * 0.9 * 0.6 * 1.5)
  expect_equal(
    strat_number(out, "expected respondents"),
    want,
    tolerance = 0.05
  )
  x <- fits$rates
  want <- sum(x$detail$.n * c(0.9, 0.8, 0.7))
  expect_equal(
    strat_number(capture.output(print(x)), "expected respondents"),
    want,
    tolerance = 0.05
  )
  expect_length(
    strat_rows(capture.output(print(fits$capped)), "expected respondents"),
    0L
  )
})

test_that("the bounds entry counts the active bounds by source", {
  fits <- strat_fits()
  cases <- list(
    budget = "1 active (1 take_all)",
    capped = "1 active (1 max_n_stratum)",
    unspent = "3 active (3 max_n_stratum)",
    domains = NULL
  )
  checked <- character(0)
  for (nm in names(cases)) {
    x <- fits[[nm]]
    b <- summary(x)$bounds
    printed <- strat_rows(capture.output(print(x)), "bounds")
    if (is.null(cases[[nm]])) {
      expect_length(printed, 0L)
      expect_false(any(b$binding))
    } else {
      expect_identical(printed, cases[[nm]], label = nm)
      expect_identical(
        as.integer(sub(" .*", "", printed)),
        sum(b$binding),
        label = nm
      )
    }
    out <- capture.output(print(summary(x)))
    table <- strat_table(
      out,
      sprintf("Bounds (%d of %d strata at a bound)", sum(b$binding), nrow(b))
    )
    expect_length(table, if (any(b$binding)) sum(b$binding) + 1L else 0L)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(cases))
})

test_that("an unspent budget prints its remainder", {
  x <- strat_fits()$unspent
  printed <- strat_rows(capture.output(print(x)), "budget")
  expect_identical(
    printed,
    sprintf(
      "2000 (not binding at the upper bounds, %s unspent)",
      .fmt_amount(2000 - x$cost)
    )
  )
  printed <- strat_rows(capture.output(print(strat_fits()$budget)), "budget")
  expect_identical(printed, "3500")
})

test_that("the summary blocks show the field and continuous values", {
  skip_on_cran()
  fits <- strat_fits()
  checked <- character(0)
  for (nm in c("budget", "cluster", "rates")) {
    x <- fits[[nm]]
    s <- summary(x)
    out <- capture.output(print(s))
    field <- strat_table(out, "Integer solution")
    continuous <- strat_table(out, "Continuous solution")
    expect_identical(strat_number(field, "n"), as.numeric(s$overall$n))
    expect_equal(
      strat_number(continuous, "n"),
      s$continuous$n,
      tolerance = 1e-6
    )
    expect_equal(strat_number(field, "se"), s$overall$se, tolerance = 1e-3)
    expect_equal(
      strat_number(continuous, "se"),
      s$continuous$se,
      tolerance = 1e-3
    )
    allocation <- strat_table(out, "Allocation")
    expect_length(allocation, nrow(s$allocation) + 1L)
    n_col <- vapply(
      strsplit(trimws(allocation[-1L]), " +"),
      `[`,
      "",
      4L
    )
    expect_identical(as.numeric(n_col), as.numeric(s$allocation$n_integer))
    checked <- c(checked, nm)
  }
  expect_setequal(checked, c("budget", "cluster", "rates"))
})

test_that("the summary lists the planning inputs that vary by stratum", {
  fits <- strat_fits()
  inputs <- strat_table(
    capture.output(print(summary(fits$rates))),
    "Planning inputs"
  )
  expect_match(inputs[1L], "^stratum +resp_rate +unit_cost$")
  inputs <- strat_table(
    capture.output(print(summary(fits$eligible))),
    "Planning inputs"
  )
  expect_match(inputs[1L], "^stratum +unit_cost$")
  out <- capture.output(print(summary(fits$domains)))
  expect_false("Planning inputs" %in% out)
  expect_identical(
    strat_rows(capture.output(print(summary(fits$eligible))), "resp_rate"),
    "0.9"
  )
})

test_that("an assessment prints a continuous size with seven digits", {
  x <- strat_fits()$rates
  out <- capture.output(print(prec_alloc(x, solution = "continuous")))
  shown <- strat_rows(out, "n")
  expect_match(shown, "\\(continuous solution\\)$")
  expect_equal(
    strat_number(out, "n"),
    sum(x$continuous$detail$.n),
    tolerance = 1e-7
  )
  out <- capture.output(print(prec_alloc(x, n = x$detail$.n)))
  expect_identical(strat_rows(out, "n"), format(sum(x$detail$.n)))
})

test_that("the title names the stages read from the take columns", {
  fits <- strat_fits()
  expect_identical(
    capture.output(print(fits$three))[1L],
    "Stratified allocation (optimal, 3 stages, 2 strata)"
  )
  expect_identical(
    capture.output(print(summary(fits$cluster)))[1L],
    "Stratified allocation (optimal, 2 stages, 2 strata)"
  )
  expect_identical(.alloc_stages(data.frame(stratum = "A", n = 1)), 1L)
  expect_identical(.alloc_stages(data.frame(stratum = "A", n_1 = 1)), 2L)
  expect_identical(
    .alloc_stages(data.frame(stratum = "A", n_1 = 1, take_2 = 2, take_3 = 3)),
    3L
  )
})

test_that("a long entry breaks between words inside the width", {
  rows <- list(
    note = c("11% in A", "precision uses a with-replacement first stage")
  )
  out <- .block_lines(rows, width = 40L)
  expect_true(all(nchar(out) <= 40L))
  expect_identical(
    paste(trimws(sub("^  note", "", out)), collapse = " "),
    "11% in A, precision uses a with-replacement first stage"
  )
})

test_that("a stratified assessment summary names its basis", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(500, 800),
    sd = c(3, 4),
    mean = 10
  )
  f <- n_alloc(fr, cv = 0.02)
  a <- prec_alloc(f, solution = "continuous")
  s <- summary(a)
  expect_identical(s$basis, "continuous solution")
  out <- capture.output(print(s))
  expect_identical(out[3L], "Continuous solution")
  expect_identical(
    trimws(sub("^  n", "", out[4L])),
    .fmt_sig(sum(f$continuous$detail$.n), 7L)
  )
  s <- summary(prec_alloc(f, n = f$detail$.n))
  expect_identical(s$basis, "supplied allocation")
  expect_identical(capture.output(print(s))[3L], "Supplied allocation")
  expect_identical(summary(f)$basis, "integer solution")
})

## With domains, print() stopped with a 'names' error when no domain cv
## exists (no sd, var or p, or sd without a mean), and prec_alloc() printed
## "worst domain cv NA". Oracle: the domain table of the result (rung 5).

test_that("a domain without a precision prints its sizes alone", {
  fr <- data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200)
  )
  sd_only <- transform(fr, sd = c(12, 18, 10, 16), unit_cost = 10)
  fits <- list(
    size = n_alloc(fr, domains = "province", n = 100, alloc = "proportional"),
    power = n_alloc(
      fr,
      domains = "province",
      n = 100,
      alloc = "power",
      alloc_q = 0.8
    ),
    sd_n = n_alloc(sd_only, domains = "province", n = 100),
    sd_budget = n_alloc(sd_only, domains = "province", budget = 1000)
  )
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expect_true(all(is.na(f$domains$.cv)), info = nm)
    lines <- capture.output(print(f))
    expect_length(grep("worst domain|NA", lines), 0L)
    dom <- strat_table(lines, "Domains")
    expect_identical(trimws(dom[1L]), "province   n", info = nm)
    expect_identical(
      as.numeric(sub("^\\S+\\s+", "", dom[-1L])),
      as.numeric(f$domains$.n),
      info = nm
    )
    expect_length(
      grep("NA", capture.output(print(summary(f)))),
      0L
    )
  }
  expect_length(
    strat_table(capture.output(print(summary(fits$size))), "Domain precision"),
    0L
  )
  prec <- strat_table(
    capture.output(print(summary(fits$sd_n))),
    "Domain precision"
  )
  expect_match(prec[1L], "^province +se +moe$")

  a <- prec_alloc(sd_only, n = c(20, 30, 20, 30), domains = "province")
  lines <- capture.output(print(a))
  expect_length(grep("worst domain|NA", lines), 0L)

  with_mean <- transform(sd_only, mean = 50)
  f <- n_alloc(with_mean, domains = "province", n = 100)
  expect_identical(
    strat_number(capture.output(print(f)), "worst domain cv"),
    as.numeric(.fmt_sig(max(f$domains$.cv)))
  )
})

test_that("the domain tables carry the domain columns and no internal key", {
  fr <- data.frame(
    province = c("North", "North", "South", "South"),
    zone = c("A", "B", "A", "B"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = 50
  )
  f <- n_alloc(fr, domains = "province", n = 100)
  a <- prec_alloc(fr, n = c(20, 30, 20, 30), domains = c("province", "zone"))
  tables <- list(
    f$continuous$domains,
    f$domains,
    summary(f)$domains,
    design_df(f)$domains,
    a$domains,
    summary(a)$domains,
    design_df(a)$domains
  )
  for (tab in tables) {
    expect_false(".domain" %in% names(tab))
  }
  expect_identical(f$continuous$domains$province, c("North", "South"))
  expect_identical(summary(a)$domains$zone, c("A", "B", "A", "B"))
})

## Stratum names that repeat across domains left rows of the per-stratum
## tables that could not be told apart. Oracle: the identifying columns of
## the input frame (rung 1, the input itself).

repeated_strata <- function() {
  data.frame(
    province = rep(c("North", "South"), each = 2),
    zone = rep(1:2, each = 2),
    stratum = rep(c("Urban", "Rural"), 2),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = 50,
    unit_cost = 1:4
  )
}

test_that("per-stratum tables name the domains of repeated stratum names", {
  fr <- repeated_strata()
  key_rows <- function(lines, title) {
    tab <- strat_table(lines, title)
    cells <- strsplit(trimws(tab), " {2,}")
    keys <- vapply(cells, function(v) paste(v[1:3], collapse = " "), "")
    expect_identical(keys[1L], "province zone stratum", info = title)
    keys[-1L]
  }
  ids <- paste(fr$province, fr$zone, fr$stratum)
  cols <- c("province", "zone")
  f <- n_alloc(fr, domains = cols, n = 120, min_n_stratum = 30)
  s <- summary(f)
  for (part in c("allocation", "precision", "bounds")) {
    expect_identical(
      as.list(s[[part]][1:3]),
      as.list(fr[1:3]),
      info = part
    )
  }
  lines <- capture.output(print(s))
  for (title in c(
    "Allocation",
    "Precision by stratum",
    "Bounds (4 of 4 strata at a bound)",
    "Planning inputs"
  )) {
    expect_identical(key_rows(lines, title), ids, info = title)
  }

  a <- prec_alloc(fr, n = c(20, 40, 20, 40), domains = cols, min_n_stratum = 30)
  s <- summary(a)
  expect_identical(as.list(s$bounds[1:3]), as.list(fr[1:3]))
  expect_identical(s$bounds$.within_bounds, c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(key_rows(capture.output(print(s)), "Allocation"), ids)
})

test_that("the stage tables name the domains of repeated stratum names", {
  fr <- repeated_strata()[c("province", "stratum", "N")]
  fr$N_1 <- c(40, 60, 36, 64)
  fr$take_2 <- 10
  fr$icc_1 <- 0.05
  ids <- paste(fr$province, fr$stratum)
  check <- function(f, titles) {
    lines <- capture.output(print(summary(f)))
    for (title in titles) {
      cells <- strsplit(trimws(strat_table(lines, title)), " {2,}")
      keys <- vapply(cells, function(v) paste(v[1:2], collapse = " "), "")
      expect_identical(keys, c("province stratum", ids), info = title)
    }
  }
  two <- n_alloc(
    fr,
    domains = "province",
    n = 500,
    alloc = "proportional",
    fpc = "unit"
  )
  check(two, "Stage decisions")
  expect_match(
    paste(trimws(capture.output(print(two))), collapse = " "),
    "25% in North/Urban, 25% in North/Rural, 25% in South/Urban, 25% in South/Rural",
    fixed = TRUE
  )
  three <- transform(fr, take_3 = 2, icc_2 = 0.1)
  three <- n_alloc(
    three,
    domains = "province",
    n = 1000,
    alloc = "proportional",
    fpc = "unit"
  )
  check(three, c("Stage decisions", "Stage decisions, continuous"))
})

test_that("unique stratum names keep a table without domain columns", {
  fr <- repeated_strata()
  fr$stratum <- paste0("s", 1:4)
  s <- summary(n_alloc(fr, domains = "province", n = 100))
  for (part in c("allocation", "precision", "bounds")) {
    expect_identical(names(s[[part]])[1L], "stratum", info = part)
    expect_false("province" %in% names(s[[part]]), info = part)
  }
  fr <- repeated_strata()
  fr$stratum <- NULL
  s <- summary(n_alloc(fr, domains = "province", n = 100))
  expect_identical(names(s$allocation)[1:2], c("stratum", "population"))
})
