## Console display of multi-indicator sizes and their assessments
##
## Each printed value is read back from the row its label names and
## compared with the result object, the oracle for a display (rung 5).

ml_rows <- function(lines, label) {
  hit <- grep(sprintf("^  %s {2,}", label), lines, value = TRUE)
  sub(sprintf("^  %s +", label), "", hit)
}

ml_table <- function(lines, title) {
  start <- which(lines == title)
  if (length(start) == 0L) {
    return(character(0))
  }
  end <- which(lines == "" & seq_along(lines) > start)
  end <- if (length(end)) end[1L] - 1L else length(lines)
  lines[(start + 1L):end]
}

ml_cells <- function(line) strsplit(trimws(line), " {2,}")[[1]]

ml_fits <- function() {
  ind <- data.frame(
    name = c("stunting", "vaccination", "anemia"),
    p = c(0.30, 0.70, 0.10),
    moe = c(0.05, 0.05, 0.03)
  )
  dom <- data.frame(
    name = c("a", "a", "b", "b"),
    region = c("N", "S", "N", "S"),
    p = c(0.30, 0.35, 0.10, 0.12),
    moe = c(0.05, 0.05, 0.03, 0.03)
  )
  shares <- data.frame(
    name = c("a", "b", "a", "b"),
    region = c("N", "N", "S", "S"),
    p = c(0.5, 0.1, 0.3, 0.05),
    moe = c(0.02, 0.03, 0.05, 0.01),
    share = c(0.8, 0.8, 0.2, 0.2)
  )
  list(
    simple = n_multi(ind),
    rates = n_multi(ind, resp_rate = 0.8, eligibility_rate = 0.9),
    eligible = n_multi(ind, resp_rate = 0.85, eligible_per_unit = 1.3),
    deff = n_multi(transform(ind, deff = c(2, 1.5, 2.5)), resp_rate = 0.9),
    cases = n_multi(data.frame(
      name = c("stunting", "deaths"),
      p = c(0.3, 0.02),
      moe = c(0.05, 0.01),
      min_cases = c(NA, 60)
    )),
    floor = n_multi(
      data.frame(
        name = c("a", "interviews"),
        p = c(0.3, NA),
        moe = c(0.05, NA),
        min_respondents = c(NA, 900)
      ),
      resp_rate = 0.75
    ),
    tie = n_multi(data.frame(name = c("x", "y"), p = 0.3, moe = 0.05)),
    domains = n_multi(dom, domains = "region"),
    natural = n_multi(
      shares,
      domains = "region",
      domain_sampling = "natural"
    ),
    dom_floor = n_multi(dom, domains = "region", min_n_domain = 800),
    second = n_multi(
      data.frame(
        name = c("a", "b", "a", "b"),
        region = c("N", "N", "S", "S"),
        p = c(0.3, 0.1, 0.3, 0.1),
        moe = c(0.05, 0.1, 0.05, 0.02)
      ),
      domains = "region"
    )
  )
}

test_that("every multi-indicator display fits 60 columns", {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  fits <- ml_fits()
  seen <- character(0)
  for (nm in names(fits)) {
    for (out in list(
      capture.output(print(fits[[nm]])),
      capture.output(print(summary(fits[[nm]]))),
      capture.output(print(prec_multi(fits[[nm]])))
    )) {
      expect_lte(max(nchar(out, type = "width")), 60L, label = nm)
    }
    seen <- c(seen, nm)
  }
  expect_setequal(
    seen,
    c(
      "simple",
      "rates",
      "eligible",
      "deff",
      "cases",
      "floor",
      "tie",
      "domains",
      "natural",
      "dom_floor",
      "second"
    )
  )
})

test_that("the printed n and yield are the field size and its yield", {
  fits <- ml_fits()
  for (nm in c("simple", "rates", "eligible", "domains", "natural")) {
    x <- fits[[nm]]
    out <- capture.output(print(x))
    n <- as.numeric(sub(" .*$", "", ml_rows(out, "n")))
    expect_identical(n, as.numeric(x$n), label = nm)
    s <- summary(x)
    if (is.na(s$sizes["respondents"])) {
      expect_length(ml_rows(out, "expected respondents"), 0L)
    } else {
      expect_identical(
        ml_rows(out, "expected respondents"),
        sprintf("%.1f", s$sizes[["respondents"]]),
        label = nm
      )
    }
  }
  expect_identical(
    ml_rows(capture.output(print(fits$eligible)), "expected respondents"),
    sprintf("%.1f", 348 * 1.3 * 0.85)
  )
})

test_that("the assumptions name the shared inputs", {
  fits <- ml_fits()
  flat <- function(x) {
    out <- capture.output(print(x))
    i <- grep("^  assumptions ", out)
    paste(trimws(sub("^  assumptions", "", out[i:(i + 1L)])), collapse = " ")
  }
  expect_match(flat(fits$rates), "resp_rate = 0.8, eligibility_rate = 0.9")
  expect_match(flat(fits$eligible), "eligible_per_unit = 1.3")
  expect_match(flat(fits$dom_floor), "min_n_domain = 800")
  expect_false(grepl("deff", flat(fits$deff)))
})

test_that("the Binding table lists every binding indicator at the field size", {
  fits <- ml_fits()
  for (nm in c("simple", "rates", "cases", "tie", "domains", "natural")) {
    x <- fits[[nm]]
    s <- summary(x)
    ind <- s$indicators[s$indicators$binding, , drop = FALSE]
    rows <- ml_table(capture.output(print(x)), "Binding")[-1L]
    expect_length(rows, nrow(ind))
    for (i in seq_len(nrow(ind))) {
      cells <- ml_cells(rows[i])
      expect_identical(cells[1L], ind$name[i], label = nm)
      if (!is.na(ind$domain[i])) {
        expect_identical(cells[2L], ind$domain[i], label = nm)
      }
      expect_identical(
        cells[length(cells) - (ind$constraint[i] != "precision")],
        .fmt_versus(ind$achieved[i], ind$target[i]),
        label = nm
      )
    }
  }
  expect_identical(
    nrow(summary(fits$tie)$indicators[summary(fits$tie)$indicators$binding, ]),
    1L
  )
  rows <- ml_table(capture.output(print(fits$cases)), "Binding")
  expect_match(rows[1L], "set by$")
  expect_match(rows[2L], "^deaths .* min_cases$")
  rows <- ml_table(capture.output(print(fits$floor)), "Binding")
  expect_match(rows[2L], "^interviews +min_respondents$")
})

test_that("the domain table gives each domain's size and what binds it", {
  fits <- ml_fits()
  for (nm in c("domains", "natural", "dom_floor")) {
    s <- summary(fits[[nm]])
    for (out in list(
      capture.output(print(fits[[nm]])),
      capture.output(print(s))
    )) {
      tab <- ml_table(out, "Domains")
      natural <- nm == "natural"
      expect_match(
        tab[1L],
        if (natural) "^region +expected n +binding$" else "^region +n +binding$"
      )
      rows <- lapply(tab[-1L], ml_cells)
      expect_identical(vapply(rows, `[`, "", 1L), s$domains$domain, label = nm)
      expect_identical(
        vapply(rows, `[`, "", 2L),
        if (natural) {
          sprintf("%.1f", s$domains$integer)
        } else {
          format(s$domains$integer)
        },
        label = nm
      )
      expect_identical(
        vapply(rows, `[`, "", 3L),
        sub("^\\((.*)\\)$", "\\1", s$domains$binding),
        label = nm
      )
    }
  }
})

test_that("the largest domain names what sets its requirement", {
  fits <- ml_fits()
  cases <- list(
    domains = "451 (binding b)",
    natural = "2401 (binding a)",
    dom_floor = "800 (binding min_n_domain)",
    second = "865 (binding b)"
  )
  for (nm in names(cases)) {
    x <- fits[[nm]]
    expect_identical(
      ml_rows(capture.output(print(x)), "largest domain"),
      cases[[nm]],
      label = nm
    )
    expect_identical(
      ml_rows(capture.output(print(summary(x))), "largest domain"),
      cases[[nm]],
      label = nm
    )
    expect_identical(
      as.numeric(sub(" .*$", "", cases[[nm]])),
      as.numeric(.whole_count(x$n_domain_max)),
      label = nm
    )
  }
  expect_identical(
    ml_rows(capture.output(print(summary(fits$dom_floor))), "binding"),
    "min_n_domain"
  )
})

test_that("the summary Precision table shows every indicator", {
  fits <- ml_fits()
  for (nm in c("simple", "deff", "cases", "domains")) {
    s <- summary(fits[[nm]])
    ind <- s$indicators
    out <- capture.output(print(s))
    tab <- ml_table(out, "Precision")
    expect_length(tab, nrow(ind) + 1L)
    head <- ml_cells(tab[1L])
    rows <- lapply(tab[-1L], ml_cells)
    field <- match("integer", head)
    needs <- match("needs", head)
    for (i in seq_len(nrow(ind))) {
      expect_identical(
        rows[[i]][field],
        .fmt_versus(ind$achieved[i], ind$target[i]),
        label = nm
      )
      expect_identical(
        as.numeric(rows[[i]][needs]),
        as.numeric(.whole_count(ind$needs[i])),
        label = nm
      )
    }
  }
  head <- ml_cells(ml_table(
    capture.output(print(summary(fits$deff))),
    "Precision"
  )[1L])
  expect_identical(head, c("name", "target", "integer", "deff", "needs"))
})

test_that("a wide summary Precision table splits within 60 columns", {
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  long <- paste(rep("indicator", 5), collapse = "_")
  x <- n_multi(data.frame(
    name = c(long, "spend", "floor"),
    p = c(0.3, NA, NA),
    var = c(NA, 250000, NA),
    mean = c(NA, 1200, NA),
    moe = c(0.05, NA, NA),
    cv = c(NA, 0.05, NA),
    min_respondents = c(NA, NA, 900),
    resp_rate = c(0.93, 0.83, 0.77),
    deff = c(1.5, 2, 1)
  ))
  out <- capture.output(print(summary(x)))
  expect_lte(max(nchar(out)), 60L)
  more <- ml_table(out, "Precision, continued")
  expect_match(more[1L], "^name +respondents +set by$")
  expect_identical(
    vapply(lapply(more[-1L], ml_cells), `[`, "", 2L),
    sprintf("%.1f", summary(x)$indicators$respondents)
  )
})

test_that("an assessment prints its sizes and precision from the object", {
  ind <- data.frame(
    name = c("stunting", "vaccination", "anemia"),
    p = c(0.30, 0.70, 0.10)
  )
  shared <- prec_multi(transform(ind, n = 400))
  out <- capture.output(print(shared))
  expect_identical(out[1L], "Multi-indicator precision (3 indicators)")
  expect_identical(ml_rows(out, "n"), "400")
  tab <- ml_table(out, "Precision")
  expect_identical(ml_cells(tab[1L]), c("name", "se", "moe", "rmoe", "cv"))
  rows <- lapply(tab[-1L], ml_cells)
  d <- shared$detail
  for (col in c("se", "moe", "rmoe", "cv")) {
    expect_identical(
      vapply(rows, `[`, "", match(col, ml_cells(tab[1L]))),
      .fmt_sig(d[[paste0(".", col)]]),
      label = col
    )
  }

  varied <- prec_multi(transform(ind, n = c(400, 400, 500)))
  out <- capture.output(print(varied))
  expect_length(ml_rows(out, "n"), 0L)
  rows <- lapply(ml_table(out, "Precision")[-1L], ml_cells)
  expect_identical(vapply(rows, `[`, "", 2L), c("400", "400", "500"))

  fit <- prec_multi(ml_fits()$simple, solution = "continuous")
  n <- fit$params$indicators$n[1L]
  expect_false(n == floor(n))
  shown <- ml_rows(capture.output(print(fit)), "n")
  value <- as.numeric(sub(" .*$", "", shown))
  expect_equal(value, n, tolerance = 5e-7)
  expect_identical(shown, paste(.fmt_sig(n, 7L), "(continuous solution)"))
})

test_that("a domain assessment gives each domain its size", {
  x <- prec_multi(ml_fits()$domains)
  out <- capture.output(print(x))
  expect_identical(out[1L], "Multi-indicator precision (2 domains)")
  tab <- ml_table(out, "Precision")
  expect_identical(
    ml_cells(tab[1L]),
    c("name", "region", "n", "se", "moe", "rmoe", "cv")
  )
  rows <- lapply(tab[-1L], ml_cells)
  inputs <- x$params$indicators
  key <- paste(x$detail$region, x$detail$name)
  n <- inputs$n[match(key, paste(inputs$region, inputs$name))]
  expect_identical(vapply(rows, `[`, "", 3L), .fmt_sig(n, 7L))
  expect_identical(vapply(rows, `[`, "", 2L), x$detail$region)
})

## A table without a name column numbers its rows. The sizes printed are
## the input sizes, row for row.
test_that("an assessment of an unnamed table prints its numbered rows", {
  one <- prec_multi(data.frame(p = 0.05, n = 400), prop_method = "wilson")
  out <- capture.output(print(one))
  expect_identical(ml_rows(out, "n"), "400")
  row <- ml_cells(ml_table(out, "Precision")[2L])
  expect_identical(row[1L], "1")
  expect_identical(row[2L], .fmt_sig(one$detail$.se))

  two <- prec_multi(data.frame(p = c(0.05, 0.3), n = c(400, 200)))
  tab <- ml_table(capture.output(print(two)), "Precision")
  expect_identical(ml_cells(tab[1L])[1:2], c("name", "n"))
  rows <- lapply(tab[-1L], ml_cells)
  expect_identical(vapply(rows, `[`, "", 1L), c("1", "2"))
  expect_identical(vapply(rows, `[`, "", 2L), c("400", "200"))

  dom <- prec_multi(
    data.frame(region = c("a", "b"), p = c(0.05, 0.3), n = c(400, 200)),
    domains = "region"
  )
  rows <- lapply(
    ml_table(capture.output(print(dom)), "Precision")[-1L],
    ml_cells
  )
  expect_identical(vapply(rows, `[`, "", 2L), c("a", "b"))
  expect_identical(vapply(rows, `[`, "", 3L), c("400", "200"))

  fit <- n_multi(data.frame(p = c(0.2, 0.4), moe = c(0.05, 0.04)))
  back <- prec_multi(fit, solution = "continuous")
  expect_identical(
    ml_rows(capture.output(print(back)), "n"),
    paste(.fmt_sig(fit$continuous$n, 7L), "(continuous solution)")
  )
})
