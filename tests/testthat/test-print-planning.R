## Console display of planning components
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

pl_row <- function(lines, label) {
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

pl_table <- function(lines, title) {
  i <- which(lines == title)
  if (length(i) == 0L) {
    return(NULL)
  }
  end <- i + 1L
  while (end < length(lines) && nzchar(lines[end + 1L])) {
    end <- end + 1L
  }
  utils::read.table(
    text = gsub("(design|variance) (df|share)", "\\1_\\2", lines[(i + 1L):end]),
    header = TRUE,
    sep = "",
    colClasses = "character",
    check.names = FALSE
  )
}

pl_print <- function(x) {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  capture.output(print(x))
}

pl_x <- function() {
  set.seed(867)
  rlnorm(500, meanlog = 6, sdlog = 1.5)
}

test_that("variance components print one figure per row", {
  set.seed(1618)
  frame3 <- data.frame(
    income = rnorm(400, 50000, 10000),
    district = rep(1:20, each = 20),
    village = rep(1:100, each = 4)
  )
  vc <- varcomp(income ~ district / village, data = frame3)
  out <- pl_print(vc)
  expect_identical(out[1], "Variance components (3 stages)")
  expect_identical(pl_row(out, "icc"), paste(.fmt_sig(vc$icc), collapse = ", "))
  expect_identical(
    pl_row(out, "var_ratio"),
    paste(.fmt_sig(vc$var_ratio), collapse = ", ")
  )
  expect_identical(pl_row(out, "between_relvar"), .fmt_sig(vc$between_relvar))
  expect_identical(
    pl_row(out, "within_relvar_1"),
    .fmt_sig(vc$within_relvar[[1]])
  )
  expect_identical(
    pl_row(out, "within_relvar_2"),
    .fmt_sig(vc$within_relvar[[2]])
  )
  expect_identical(pl_row(out, "unit_relvar"), .fmt_sig(vc$unit_relvar))
  expect_identical(
    pl_row(out, "design"),
    "SRS stage 1, SRS stage 2, frame, ratio estimator"
  )
  expect_identical(pl_print(summary(vc)), out)
})

test_that("stratified components keep every column of $strata", {
  set.seed(2718)
  frame_s <- data.frame(
    income = rnorm(400, 50000, 10000),
    district = rep(1:40, each = 10),
    region = rep(c("North", "South"), each = 200)
  )
  vc <- varcomp(income ~ district, data = frame_s, strata = ~region)
  out <- pl_print(vc)
  expect_lte(max(nchar(out)), 60L)
  a <- pl_table(out, "Strata")
  b <- pl_table(out, "Strata, continued")
  shown <- cbind(a, b[-1L])
  expect_setequal(names(shown), names(vc$strata))
  for (nm in setdiff(names(vc$strata), "stratum")) {
    expect_identical(shown[[nm]], .fmt_sig(vc$strata[[nm]]), info = nm)
  }
})

test_that("components derived from a design effect report what is unidentified", {
  vc <- varcomp(deff = 1.8, take = 25, cv_take = 0.4)
  out <- pl_print(vc)
  take <- vc$params$take
  expect_identical(pl_row(out, "icc"), .fmt_sig(vc$icc))
  expect_identical(
    pl_row(out, "basis"),
    sprintf(
      "deff = %s at take = %s (nominal 25, size-weighted)",
      .fmt_sig(vc$var_ratio * (1 + vc$icc * (take - 1))),
      .fmt_sig(take)
    )
  )
  expect_match(
    pl_row(out, "note"),
    "^between_relvar, within_relvar and unit_relvar are not"
  )
  expect_length(pl_row(out, "unit_relvar"), 0L)
  se <- varcomp(se = 0.02, n = 1000, p = 0.3, take = 25)
  out <- pl_print(se)
  expect_identical(pl_row(out, "unit_relvar"), "2.333 (from p)")
  expect_match(pl_row(out, "note"), "^between_relvar and within_relvar are not")
  expect_match(pl_row(out, "basis"), "at take = 25$")
})

test_that("a design effect prints its value, its parts and its basis", {
  frame <- data.frame(
    N = c(50000, 120000),
    n = c(600, 400),
    sd = c(12, 20),
    mean = c(55, 48)
  )
  one <- design_effect(icc = 0.05, take = 25)
  out <- pl_print(one)
  expect_identical(
    out,
    c(
      "Design effect (planning)",
      "  deff   2.2",
      "  basis  cluster variance model"
    )
  )
  d <- design_effect(icc = 0.05, take = 25, strata = frame)
  comp <- attr(d, "components")
  out <- pl_print(d)
  expect_identical(pl_row(out, "deff"), .fmt_sig(as.double(d)))
  expect_identical(
    pl_row(out, "components"),
    paste(
      c("clustering", "weighting", "stratification"),
      .fmt_sig(comp),
      collapse = ", "
    )
  )
  s <- pl_print(summary(d))
  tab <- pl_table(s, "Components")
  expect_identical(tab$deff, .fmt_sig(c(unname(comp), as.double(d))))
  expect_identical(tab$component[4], "overall")
  expect_identical(pl_row(s, "rule"), "the components multiply")
  notes <- attr(d, "notes")
  expect_identical(pl_row(s, "clustering"), unname(notes[["cluster"]]))
  expect_identical(pl_row(s, "stratification"), unname(notes[["strata"]]))
  expect_length(pl_row(pl_print(summary(one)), "rule"), 0L)
  expect_lte(max(nchar(s)), 60L)
})

test_that("design df prints the count it rests on and the adjustment", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(12000, 30000, 8000),
    sd = c(5, 8, 3),
    mean = c(10, 20, 5),
    icc_1 = 0.05,
    take_2 = 12
  )
  d <- design_df(n_alloc(frame, n = 3000))
  out <- pl_print(d)
  expect_identical(
    pl_row(out, "df"),
    sprintf("%g (%g PSUs - 3 strata)", as.double(d), attr(d, "n_units"))
  )
  s <- pl_print(summary(d))
  tab <- pl_table(s, "Strata")
  st <- attr(d, "strata")
  expect_identical(tab$units, as.character(c(st$n_units, attr(d, "n_units"))))
  expect_identical(tab$design_df, as.character(c(st$df, as.double(d))))
  expect_null(tab$status)

  skewed <- data.frame(
    stratum = c("a", "b"),
    N = c(500, 50000),
    sd = c(200, 5),
    mean = c(1000, 20)
  )
  fit <- n_alloc(skewed, n = 400, alloc = "proportional")
  satt <- design_df(fit, method = "satterthwaite")
  out <- pl_print(satt)
  expect_identical(
    pl_row(out, "df"),
    sprintf("%s (Satterthwaite)", .fmt_sig(as.double(satt)))
  )
  expect_identical(
    pl_row(out, "nominal"),
    sprintf("%g (400 units - 2 strata)", attr(satt, "nominal"))
  )
  s <- pl_print(summary(satt))
  expect_lte(max(nchar(s)), 60L)
  tab <- pl_table(s, "Strata")
  expect_identical(tab$design_df[3], .fmt_sig(as.double(satt)))
  expect_identical(
    tab$variance_share,
    .fmt_sig(c(attr(satt, "strata")$.share, 1))
  )
  counts <- pl_print(summary(design_df(n_psu = 300, n_strata = 20)))
  expect_identical(
    pl_row(counts, "note"),
    "per-stratum counts were not supplied"
  )
  expect_identical(pl_table(counts, "Overall")$design_df, "280")
})

test_that("stratum boundaries print the design, the take-all stratum and the target", {
  x <- pl_x()
  fits <- list(
    neyman = strata_bound(x, n_strata = 4, n = 100),
    power = strata_bound(
      x,
      n_strata = 4,
      n = 100,
      alloc = "power",
      alloc_q = 0.5
    ),
    take_all = strata_bound(
      x,
      n_strata = 3,
      n = 80,
      take_all_above = quantile(x, 0.95)
    ),
    cv = strata_bound(x, n_strata = 4, cv = 0.08, deff = 1.8, resp_rate = 0.85)
  )
  for (nm in names(fits)) {
    sb <- fits[[nm]]
    out <- pl_print(sb)
    expect_lte(max(nchar(out)), 60L)
    expect_identical(pl_row(out, "n"), as.character(sb$n), info = nm)
    tab <- pl_table(out, "Strata")
    expect_identical(as.numeric(tab$n), as.numeric(sb$strata$n), info = nm)
    expect_identical(as.numeric(tab$N), as.numeric(sb$strata$N), info = nm)
    expect_identical(tab$upper, .fmt_boundary(sb$strata$upper), info = nm)
    expect_identical(pl_print(summary(sb)), out)
  }
  expect_identical(
    pl_row(pl_print(fits$power), "allocation"),
    "power, alloc_q = 0.5"
  )
  expect_identical(
    pl_row(pl_print(fits$take_all), "take all"),
    sprintf(
      "stratum %s, values above %s",
      fits$take_all$strata$stratum[fits$take_all$strata$take_all],
      .fmt_boundary(unname(quantile(x, 0.95)))
    )
  )
  expect_length(pl_row(pl_print(fits$neyman), "take all"), 0L)
  cv <- pl_print(fits$cv)
  expect_identical(
    pl_row(cv, "cv"),
    sprintf("%s (target 0.08)", .fmt_versus(fits$cv$cv, 0.08))
  )
  expect_identical(
    pl_row(cv, "expected respondents"),
    sprintf("%.1f", fits$cv$n * 0.85)
  )
  expect_identical(pl_row(cv, "assumptions"), "deff = 1.8, resp_rate = 0.85")
  expect_length(pl_row(pl_print(fits$neyman), "expected respondents"), 0L)
})
