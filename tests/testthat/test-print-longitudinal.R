## Console display of rotations, overlaps, panels and schedules
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

lg_row <- function(lines, label) {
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

lg_table <- function(lines, title) {
  i <- which(lines == title)
  if (length(i) == 0L) {
    return(NULL)
  }
  end <- i + 1L
  while (end < length(lines) && nzchar(lines[end + 1L])) {
    end <- end + 1L
  }
  body <- gsub("(in|per) (sample|panel)", "\\1_\\2", lines[(i + 1L):end])
  utils::read.table(
    text = body,
    header = TRUE,
    sep = "",
    fill = TRUE,
    colClasses = "character",
    check.names = FALSE
  )
}

lg_aligned <- function(lines, title) {
  i <- which(lines == title)
  end <- i + 1L
  while (end < length(lines) && nzchar(lines[end + 1L])) {
    end <- end + 1L
  }
  header <- lines[i + 1L]
  m <- gregexpr("[^ ]+( [^ ]+)?", header)[[1L]]
  stops <- m + attr(m, "match.length") - 1L
  starts <- c(1L, utils::head(stops, -1L) + 1L)
  rows <- lines[(i + 1L):end]
  cells <- lapply(seq_along(stops), function(j) {
    trimws(substr(rows, starts[j], stops[j]))
  })
  out <- as.data.frame(
    lapply(cells, `[`, -1L),
    col.names = vapply(cells, `[`, "", 1L),
    check.names = FALSE
  )
  out
}

lg_print <- function(x) {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  capture.output(print(x))
}

lg_target <- function() n_prop(p = 0.5, moe = 0.031)
lg_ret <- c(0.878, 0.963, 0.936, 0.956)

test_that("rotations and overlaps print their life and their lags", {
  rot <- design_rotation("4-8-4")
  out <- lg_print(rot)
  expect_identical(lg_row(out, "life"), "16 periods")
  expect_identical(lg_row(out, "in sample"), "8 each period")
  expect_identical(lg_row(out, "rotation"), "4 in, 8 out, 4 in")

  ov <- design_overlap(rot)
  out <- lg_print(ov)
  tab <- lg_table(out, "Overlap by lag")
  d <- as.data.frame(ov)
  expect_identical(tab$shared, .fmt_sig(d$shared))
  expect_identical(tab$overlap, .fmt_sig(d$overlap))

  long <- lg_print(design_overlap("27"))
  first <- which(long == "Overlap by lag") + 2L
  pointer <- which(long == "16 of 26 rows shown, all in as.data.frame()")
  expect_identical(
    trimws(substr(long[first:(pointer - 1L)], 1, 3)),
    as.character(1:16)
  )
  expect_true(any(long == "16 of 26 rows shown, all in as.data.frame()"))

  plan <- n_panel(
    n_prop(p = 0.3, moe = 0.02),
    resp_rate = 0.8,
    retention = c(0.97, 0.97, 0.97, 0.85, 0.97, 0.97, 0.97),
    design = "rotating",
    rotation = "4-8-4"
  )
  resp <- design_overlap(plan)
  out <- lg_print(resp)
  expect_identical(
    out[1L],
    "Respondent overlap (planning, permanent attrition)"
  )
  expect_identical(
    lg_row(out, "respondents"),
    sprintf(
      "%s per entrant in sample each period",
      .fmt_sig(attr(resp, "in_sample"))
    )
  )
  expect_identical(
    lg_table(out, "Overlap by lag")$shared,
    .fmt_sig(as.data.frame(resp)$shared)
  )
  window <- design_overlap("2-2-2", window = 4)
  expect_identical(
    lg_row(lg_print(window), "visits"),
    sprintf("%s per unit over a window of 4 periods", .fmt_sig(window$visits))
  )
  expect_length(lg_row(lg_print(design_overlap("2-2-2")), "visits"), 0L)
})

test_that("a panel prints the whole recruitment and what it yields", {
  skip_on_cran()
  fixed <- n_panel(lg_target(), retention = lg_ret, resp_rate = 0.728)
  rot <- n_panel(
    lg_target(),
    retention = lg_ret,
    resp_rate = 0.728,
    design = "rotating",
    start = "immediate"
  )
  for (x in list(fixed, rot)) {
    out <- lg_print(x)
    expect_lte(max(nchar(out)), 60L)
    shown <- .panel_shown(x)
    op <- .panel_operational(x)
    if (identical(x$design, "fixed")) {
      expect_identical(lg_row(out, "issued"), format(shown$recruit))
      expect_identical(
        lg_row(out, "expected respondents"),
        sprintf("%d at wave %d", round(shown$head), x$target_wave)
      )
    } else {
      expect_identical(
        lg_row(out, "entrants"),
        sprintf("%d per period", shown$recruit)
      )
      expect_identical(
        lg_row(out, "expected respondents"),
        sprintf("%d pooled over %d cohorts", round(shown$head), x$n_cohorts)
      )
    }
    expect_identical(lg_row(out, "se"), .fmt_sig(op$se))
    expect_identical(
      lg_row(out, "moe"),
      sprintf("%s at 95%% (target 0.031)", .fmt_versus(op$moe, 0.031))
    )
    title <- if (identical(x$design, "fixed")) {
      "Waves of the life"
    } else {
      "Waves alive at one period"
    }
    tab <- lg_aligned(out, title)
    expect_identical(as.numeric(tab$n_resp), round(shown$wave))
    expect_identical(tab$se, .fmt_sig(op$waves$se))
  }
  short <- prec_panel(1500, lg_target(), retention = lg_ret, resp_rate = 0.728)
  out <- lg_print(short)
  expect_identical(out[1L], "Panel precision (fixed, 5-wave life)")
  expect_match(
    lg_row(out, "expected respondents"),
    "short of the 1000 the target needs$"
  )
  expect_identical(
    lg_print(fixed)[1L],
    "Panel recruitment (fixed, 5-wave life)"
  )
  assured <- n_panel(
    lg_target(),
    retention = c(0.9, 0.9),
    resp_rate = 0.8,
    assurance = 0.95
  )
  expect_identical(
    lg_row(lg_print(assured), "assurance"),
    sprintf("0.95: %d issued", ceiling(assured$n_assured))
  )
  large <- n_panel(
    n_prop(p = 0.5, moe = 0.008),
    retention = c(0.9, 0.9),
    resp_rate = 0.8,
    assurance = 0.95
  )
  expect_gt(large$n_assured, 10000)
  expect_identical(
    lg_row(lg_print(large), "assurance"),
    sprintf("0.95: %d issued", ceiling(large$n_assured))
  )
})

test_that("a panel summary adds the standing sample, the loss and the start-up", {
  skip_on_cran()
  gap <- n_panel(
    lg_target(),
    retention = c(0.9, 0.85, 0.9),
    resp_rate = 0.75,
    design = "rotating",
    start = "immediate",
    rotation = "2-2-2"
  )
  s <- summary(gap)
  out <- lg_print(s)
  expect_lte(max(nchar(out)), 60L)
  shown <- .panel_shown(gap)
  expect_identical(
    lg_row(out, "units in sample"),
    sprintf("%d across %d live cohorts", round(shown$in_sample), gap$n_cohorts)
  )
  expect_identical(
    lg_row(out, "held"),
    sprintf(
      "%d across 6 cohorts, %d of them out of sample",
      round(shown$recruit * 6),
      6L - gap$n_cohorts
    )
  )
  expect_identical(lg_row(out, "retention"), "0.85 to 0.9")
  expect_identical(
    lg_row(out, "loss at wave 1"),
    sprintf(
      "%.0f%% of the loss over the life",
      100 * gap$continuous$waves$loss_share[1]
    )
  )
  w <- lg_aligned(out, "Waves alive at one period")
  expect_identical(w$resp_prob, .fmt_sig(s$waves$resp_prob))
  p1 <- lg_aligned(out, "By period, immediate start")
  p2 <- lg_aligned(out, "By period, immediate start, continued")
  expect_identical(as.numeric(p1$entrants), round(s$periods$entrants))
  expect_identical(
    which(p2$equilibrium == "yes"),
    which(s$periods$equilibrium)
  )
})

test_that("a schedule prints its issue profile as runs", {
  skip_on_cran()
  panel <- n_panel(
    n_prop(p = 0.5, moe = 0.03),
    retention = c(0.9, 0.85, 0.9),
    resp_rate = 0.75,
    design = "rotating",
    start = "immediate",
    rotation = "2-2-2"
  )
  x <- design_schedule(
    panel,
    horizon = 8,
    horizon_policy = "continuing",
    refreshment = "entrant_register",
    rounding = "ceiling"
  )
  out <- lg_print(x)
  expect_lte(max(nchar(out)), 60L)
  v <- as.vector(tapply(x$issue$integer_issue, x$issue$period, sum))
  expect_identical(
    lg_row(out, "issue"),
    sprintf("%d at start-up, %d per period (periods 2 to 8)", v[1], v[2])
  )
  expect_identical(
    lg_row(out, "equilibrium"),
    sprintf("from period %d", x$equilibrium_from)
  )
  expect_identical(lg_row(out, "rotation"), "2 in, 2 out, 2 in")
  expect_identical(
    lg_row(out, "tail commitments"),
    sprintf("%d panel-interviews after period 8", nrow(x$tail_commitments))
  )

  s <- lg_print(summary(x))
  expect_lte(max(nchar(s)), 60L)
  prof <- lg_table(s, "Issue profile")
  expect_identical(as.numeric(prof$issue), x$issue$integer_issue)
  expect_identical(
    as.numeric(prof$continuous),
    round(x$issue$continuous_issue, 2)
  )
  expect_identical(as.numeric(prof$cohort), x$issue$cohort_issue)
  e <- x$selections$panel_issue[[1L]]
  expect_identical(
    lg_row(s, "entrants"),
    sprintf(
      "%d per period (plan %s, %+.1f%%)",
      e,
      format(signif(x$n_entrants, 4)),
      100 * (e / x$n_entrants - 1)
    )
  )
  sel <- lg_table(s, "Selections, continued")
  expect_identical(as.numeric(sel$per_panel), x$selections$panel_issue)
  ov <- lg_table(s, "Overlap the rotation produces")
  expect_identical(ov$overlap, .fmt_sig(as.data.frame(x$overlap)$overlap))
})
