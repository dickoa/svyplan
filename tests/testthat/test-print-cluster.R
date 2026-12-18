## Console display of cluster designs and their assessments
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

cl_rows <- function(lines, label) {
  hit <- grep(sprintf("^  %s {2,}", label), lines, value = TRUE)
  sub(sprintf("^  %s +", label), "", hit)
}

cl_number <- function(lines, label) {
  as.numeric(sub("^([-0-9.e+]+).*$", "\\1", cl_rows(lines, label)))
}

cl_table <- function(lines, title) {
  start <- which(lines == title)
  if (length(start) == 0L) {
    return(character(0))
  }
  end <- which(lines == "" & seq_along(lines) > start)
  end <- if (length(end)) end[1L] - 1L else length(lines)
  lines[(start + 1L):end]
}

cl_flat <- function(lines) paste(trimws(lines), collapse = " ")

cl_fits <- function() {
  rv <- (1 - 0.3) / 0.3
  ind <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  by_region <- data.frame(
    region = c("North", "South"),
    name = "coverage",
    p = c(0.5, 0.4),
    cv = 0.08,
    icc_1 = 0.05
  )
  list(
    budget = n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 100000,
      unit_relvar = rv
    ),
    named = n_cluster(
      c(ea = 500, hh = 50),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = rv
    ),
    three = n_cluster(
      c(300, 50, 10),
      icc = c(0.04, 0.10),
      unit_relvar = 0.7 / 0.3,
      cv = 0.06,
      N = c(40, 400, 12000)
    ),
    rates = n_cluster(
      c(500, 50),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = rv,
      resp_rate = c(0.95, 0.85),
      fixed_cost = 20000
    ),
    eligible = n_cluster(
      c(500, 50),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = rv,
      eligibility_rate = 0.7,
      eligible_per_unit = 1.4,
      resp_rate = 0.9
    ),
    limit = n_cluster(
      c(300, 50, 10),
      icc = c(0.04, 0.10),
      unit_relvar = 0.7 / 0.3,
      cv = 0.06,
      N = c(40, 400, 12000),
      control = list(max_nodes = 1)
    ),
    multi = n_cluster(ind, stage_cost = c(500, 50)),
    short = n_cluster(
      data.frame(
        name = c("a", "b"),
        p = c(0.35, 0.40),
        cv = c(0.15, 0.03),
        icc_1 = 0.05
      ),
      stage_cost = c(500, 50),
      budget = 1e5
    ),
    both_short = n_cluster(
      data.frame(
        name = c("a", "b"),
        p = c(0.35, 0.40),
        cv = c(0.15, 0.03),
        icc_1 = 0.05
      ),
      stage_cost = c(500, 50),
      budget = 5000
    ),
    domains = n_cluster(by_region, stage_cost = c(50, 10), domains = "region"),
    joint = n_cluster(
      by_region,
      stage_cost = c(50, 10),
      domains = "region",
      allocation = "joint",
      budget = 20000
    ),
    floor = suppressWarnings(n_cluster(
      by_region,
      stage_cost = c(50, 10),
      domains = "region",
      min_n_domain = 300
    ))
  )
}

test_that("cluster prints and summaries fit 60 columns at width 60", {
  skip_on_cran()
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- cl_fits()
  shown <- character(0)
  for (nm in names(fits)) {
    x <- fits[[nm]]
    for (obj in list(x, summary(x), prec_cluster(x))) {
      out <- capture.output(print(obj))
      expect_true(all(nchar(out) <= 60L), label = nm)
    }
    shown <- c(shown, nm)
  }
  expect_setequal(shown, names(fits))
})

test_that("the print reports the integer solution the object stores", {
  fits <- cl_fits()
  single <- c("budget", "named", "three", "rates", "eligible", "limit")
  checked <- character(0)
  for (nm in single) {
    x <- fits[[nm]]
    op <- x$integer
    out <- capture.output(print(x))
    expect_identical(
      cl_rows(out, "integer solution"),
      sprintf("%s (%d units)", paste(op$n, collapse = " x "), op$total_n),
      label = nm
    )
    expect_identical(cl_rows(out, "cost"), .fmt_amount(op$cost), label = nm)
    expect_equal(cl_number(out, "cv"), op$cv, tolerance = 1e-3, label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, single)
  out <- capture.output(print(fits$named))
  expect_match(cl_rows(out, "cv"), "\\(target 0\\.05\\)$")
  expect_identical(cl_rows(out, "stages"), "ea x hh")
  expect_length(cl_rows(capture.output(print(fits$budget)), "stages"), 0L)
})

test_that("the respondent row multiplies every rate into the field total", {
  fits <- cl_fits()
  x <- fits$rates
  expect_equal(
    cl_number(capture.output(print(x)), "expected respondents"),
    x$integer$total_n * 0.95 * 0.85,
    tolerance = 0.05
  )
  x <- fits$eligible
  out <- capture.output(print(x))
  expect_equal(
    cl_number(out, "eligible respondents"),
    x$integer$total_n * 0.9 * 0.7 * 1.4,
    tolerance = 0.05
  )
  expect_length(cl_rows(out, "expected respondents"), 0L)
  expect_length(
    cl_rows(capture.output(print(fits$budget)), "expected respondents"),
    0L
  )
})

test_that("the assumptions echo the inputs in argument names", {
  fits <- cl_fits()
  flat <- cl_flat(capture.output(print(fits$rates)))
  expect_match(flat, "resp_rate = (0.95, 0.85)", fixed = TRUE)
  expect_match(flat, "fixed_cost = 20000", fixed = TRUE)
  expect_no_match(flat, "var_ratio")
  flat <- cl_flat(capture.output(print(fits$eligible)))
  expect_match(flat, "resp_rate = 0.9,", fixed = TRUE)
  expect_match(flat, "eligibility_rate = 0.7", fixed = TRUE)
  flat <- cl_flat(capture.output(print(fits$three)))
  expect_match(flat, "N = (40, 400, 12000)", fixed = TRUE)
  expect_match(
    cl_flat(capture.output(print(fits$budget))),
    "budget = 1e+05|budget = 100000"
  )
  expect_match(cl_flat(capture.output(print(fits$joint))), "allocation = joint")
})

test_that("a stopped search loses the optimal title and gains a search row", {
  fits <- cl_fits()
  out <- capture.output(print(fits$limit))
  expect_identical(out[1L], "Cluster allocation (3 stages, cv)")
  expect_match(cl_flat(out), "search +stopped at the node limit of 1")
  expect_identical(
    capture.output(print(fits$three))[1L],
    "Optimal cluster allocation (3 stages, cv)"
  )
  expect_false(any(grepl("^  search ", capture.output(print(fits$three)))))
})

test_that("the indicator rows shown are the violated ones, else the binding", {
  fits <- cl_fits()
  cases <- c(
    multi = "Binding",
    short = "Violated",
    both_short = "Violated",
    domains = "Binding"
  )
  checked <- character(0)
  for (nm in names(cases)) {
    x <- fits[[nm]]
    ind <- summary(x)$indicators
    short <- !is.na(ind$cv) & ind$cv > ind$cv_target * (1 + 1e-9)
    out <- capture.output(print(x))
    expect_identical(
      cl_rows(out, "targets"),
      sprintf("%d of %d pass", sum(!short), length(short)),
      label = nm
    )
    table <- cl_table(out, cases[[nm]])
    want <- if (any(short)) short else ind$binding
    expect_length(table, sum(want) + 1L)
    first <- vapply(strsplit(table[-1L], " +"), `[`, "", 1L)
    expect_identical(first, ind$name[want], label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(cases))
})

test_that("domain floors count the domains whose field total meets the floor", {
  fits <- cl_fits()
  x <- fits$floor
  totals <- summary(x)$domains$total_n
  out <- capture.output(print(x))
  expect_identical(
    cl_rows(out, "domain floors"),
    sprintf("%d of %d met", sum(totals >= 300), length(totals))
  )
  expect_true(any(totals < 300) && any(totals >= 300))
  expect_length(
    cl_rows(capture.output(print(fits$domains)), "domain floors"),
    0L
  )
})

test_that("the domain table reads each whole domain design", {
  fits <- cl_fits()
  for (nm in c("domains", "joint")) {
    x <- fits[[nm]]
    od <- x$integer$domains
    table <- cl_table(capture.output(print(x)), "Domains")
    rows <- strsplit(table[-1L], " +")
    expect_identical(
      vapply(rows, function(r) paste(r[2:4], collapse = " "), ""),
      sprintf("%d x %d", od$stage_1, od$stage_2),
      label = nm
    )
    expect_identical(
      as.numeric(vapply(rows, `[`, "", 5L)),
      as.numeric(od$.total_n),
      label = nm
    )
  }
})

test_that("the summary design table pairs the field and continuous designs", {
  fits <- cl_fits()
  checked <- character(0)
  for (nm in c("rates", "three", "multi")) {
    x <- fits[[nm]]
    d <- summary(x)$design
    table <- cl_table(
      capture.output(print(summary(x))),
      "Integer and continuous solutions"
    )
    rows <- strsplit(trimws(table[-1L]), " {2,}")
    expect_length(rows, nrow(d))
    field <- vapply(rows, `[`, "", 2L)
    continuous <- vapply(rows, `[`, "", 3L)
    sizes <- !d$row %in% c("cv", "cost")
    expect_identical(as.numeric(field[sizes]), d$integer[sizes], label = nm)
    expect_equal(
      as.numeric(continuous[sizes]),
      d$continuous[sizes],
      tolerance = 1e-5,
      label = nm
    )
    expect_lte(
      abs(
        as.numeric(continuous[d$row == "cost"]) - d$continuous[d$row == "cost"]
      ),
      0.005
    )
    checked <- c(checked, nm)
  }
  expect_setequal(checked, c("rates", "three", "multi"))
})

test_that("the summary precision table has a pass column only on a failure", {
  fits <- cl_fits()
  out <- capture.output(print(summary(fits$short)))
  expect_match(cl_table(out, "Precision")[1L], " pass$")
  out <- capture.output(print(summary(fits$multi)))
  header <- cl_table(out, "Precision")[1L]
  expect_match(header, "^name +target +integer +needs$")
  needs <- vapply(strsplit(cl_table(out, "Precision")[-1L], " +"), `[`, "", 5L)
  expect_identical(
    as.numeric(needs),
    as.numeric(.whole_count(summary(fits$multi)$indicators$needs))
  )
})

test_that("an assessment at the continuous solution shows seven digits", {
  x <- cl_fits()$named
  out <- capture.output(print(prec_cluster(x, solution = "continuous")))
  expect_identical(out[1L], "Cluster precision (2 stages)")
  expect_match(cl_rows(out, "n"), "\\(continuous solution\\)$")
  expect_equal(cl_number(out, "n"), prod(x$n), tolerance = 5e-7)
  expect_identical(cl_rows(out, "stages"), "ea x hh")
  out <- capture.output(print(prec_cluster(x, n = x$integer$n)))
  expect_identical(cl_rows(out, "n"), format(x$integer$total_n))
})

test_that("a multi-indicator assessment lists its designs when they differ", {
  fits <- cl_fits()
  out <- capture.output(print(prec_cluster(fits$domains)))
  expect_identical(out[1L], "Cluster precision (2 stages, 2 domains)")
  expect_length(cl_table(out, "Designs"), 3L)
  expect_length(cl_rows(out, "design"), 0L)
  out <- capture.output(print(prec_cluster(fits$multi)))
  expect_false("Designs" %in% out)
  expect_length(cl_rows(out, "design"), 1L)
  expect_match(cl_table(out, "Precision")[1L], "^name +se +moe +rmoe +cv$")
})

test_that("a wide table splits into blocks that repeat its keys", {
  df <- data.frame(
    name = c("a", "b"),
    first_column = c("1", "2"),
    second_column = c("3", "4"),
    third_column = c("5", "6"),
    fourth_column = c("7", "8")
  )
  out <- .split_table("Inputs", df, "name", 20L, "here", width = 40L)
  expect_true(all(nchar(out) <= 40L))
  headers <- out[which(out %in% c("Inputs", "Inputs, continued")) + 1L]
  expect_true(all(startsWith(headers, "name ")))
  shown <- setdiff(unlist(strsplit(headers, " +")), "name")
  expect_identical(shown, names(df)[-1L])
})

## An eligible_per_unit column printed the argument, 1 by default, in the
## assumptions line, and summary() listed that argument as the assumption.
## Oracle: the values of the input column (rung 1, the input itself).

test_that("the assumptions show the eligible_per_unit value every row shares", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.2),
    moe = 0.05,
    icc_1 = 0.05
  )
  shown <- function(x) {
    flat <- cl_flat(capture.output(print(x)))
    m <- regmatches(flat, regexpr("eligible_per_unit = [0-9.]+", flat))
    if (length(m)) sub("eligible_per_unit = ", "", m) else NA_character_
  }
  fit <- function(epu, ...) {
    if (!is.null(epu)) {
      ind$eligible_per_unit <- epu
    }
    n_cluster(ind, stage_n = c(ea = NA, hh = 20), ...)
  }
  expect_identical(shown(fit(c(1.25, 0.8))), NA_character_)
  expect_identical(shown(fit(c(1.25, 1.25))), "1.25")
  expect_identical(
    shown(fit(c(1.25, NA), eligible_per_unit = 2)),
    NA_character_
  )
  expect_identical(shown(fit(c(1.25, NA), eligible_per_unit = 1.25)), "1.25")
  expect_identical(shown(fit(NULL, eligible_per_unit = 1.25)), "1.25")
  expect_identical(shown(fit(c(1, 1))), NA_character_)

  deff_ind <- data.frame(
    name = "a",
    p = 0.3,
    moe = 0.05,
    deff = 1.8,
    eligible_per_unit = 1.25
  )
  expect_identical(
    shown(n_cluster(deff_ind, stage_n = c(ea = NA, hh = 20))),
    "1.25"
  )

  at <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.2),
    icc_1 = 0.05,
    n_1 = 30,
    take_2 = 20
  )
  expect_identical(
    shown(prec_cluster(transform(at, eligible_per_unit = c(1.25, 0.8)))),
    NA_character_
  )
  expect_identical(
    shown(prec_cluster(transform(at, eligible_per_unit = 1.25))),
    "1.25"
  )
})

test_that("the summary lists an eligible_per_unit column by row", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.2),
    moe = 0.05,
    icc_1 = 0.05,
    eligible_per_unit = c(1.25, 0.8)
  )
  s <- summary(n_cluster(ind, stage_n = c(ea = NA, hh = 20)))
  expect_identical(s$indicators$eligible_per_unit, c(1.25, 0.8))
  expect_null(s$assumptions$eligible_per_unit)
  lines <- capture.output(print(s))
  inputs <- cl_table(lines, "Planning inputs")
  expect_match(inputs[1L], "eligible_per_unit")
  expect_match(inputs[2L], "^a .* 1\\.25$")
  expect_match(inputs[3L], "^b .* 0\\.8$")
  expect_length(grep("eligible_per_unit", cl_table(lines, "Assumptions")), 0L)

  ind$eligible_per_unit <- 1.25
  s <- summary(n_cluster(ind, stage_n = c(ea = NA, hh = 20)))
  expect_identical(s$assumptions$eligible_per_unit, 1.25)
})
