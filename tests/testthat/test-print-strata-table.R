## The sizes by stratum in the print of an allocation

## The rows of the table, split at the gaps between columns
strata_rows <- function(fit) {
  out <- capture.output(print(fit))
  at <- match("Strata", out)
  rows <- out[-seq_len(at)]
  rows <- rows[seq_len(match("", c(rows, "")) - 1L)]
  strsplit(trimws(rows), " {2,}")
}

test_that("an element allocation prints N and n by stratum", {
  frame <- data.frame(
    stratum = c("Urban", "Rural", "Remote"),
    N = c(50000, 1e5, 20000),
    sd = c(20, 25, 40),
    mean = c(80, 50, 40)
  )
  fit <- n_alloc(frame, n = 600)
  rows <- strata_rows(fit)
  expect_identical(rows[[1L]], c("stratum", "N", "n"))
  expect_identical(rows[[3L]][1:2], c("Rural", "100000"))
  printed <- as.integer(vapply(rows[-1L], `[`, "", 3L))
  expect_identical(printed, as.integer(as.data.frame(fit)$.n))
  expect_identical(sum(printed), 600L)
})

test_that("a multistage allocation prints its PSUs and takes", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(26000, 25500),
    N_1 = 200,
    cost_1 = 200,
    cost_2 = 10
  )
  one <- n_alloc(transform(frame, p = c(0.3, 0.2), icc_1 = 0.05), cv = 0.08)
  joint <- n_alloc_joint(
    frame,
    data.frame(
      stratum = c("A", "B"),
      name = "x",
      p = c(0.3, 0.2),
      icc_1 = 0.05
    ),
    targets = data.frame(name = "x", cv = 0.08)
  )
  for (fit in list(one, joint)) {
    rows <- strata_rows(fit)
    expect_identical(rows[[1L]], c("stratum", "N", "n_1", "take_2", "n"))
    for (h in 1:2) {
      v <- as.integer(rows[[h + 1L]][3:5])
      expect_identical(v[1L] * v[2L], v[3L])
    }
    totals <- vapply(rows[-1L], function(r) as.integer(r[3L]), 0L)
    expect_equal(sum(totals), fit$n_1)
  }
})

test_that("the table stops at 12 strata and says where the rest is", {
  frame <- data.frame(stratum = paste0("s", 1:14), N = 1000 * 1:14, p = 0.3)
  out <- capture.output(print(n_alloc(frame, n = 600)))
  expect_length(grep("^s[0-9]+ ", out), 12L)
  expect_true("12 of 14 rows shown, all in as.data.frame()" %in% out)
  out <- capture.output(print(n_alloc(frame[1:12, ], n = 600)))
  expect_length(grep("^s[0-9]+ ", out), 12L)
  expect_false(any(grepl("rows shown", out)))
})

test_that("a print with domains keeps the domain table alone", {
  frame <- data.frame(
    stratum = 1:4,
    region = c("N", "N", "S", "S"),
    N = 5000,
    p = 0.3
  )
  out <- capture.output(print(n_alloc(frame, cv = 0.1, domains = "region")))
  expect_true("Domains" %in% out)
  expect_false("Strata" %in% out)
})

test_that("the table prints on the smallest frames", {
  one <- n_alloc(data.frame(N = 5000, sd = 10), n = 50)
  expect_identical(strata_rows(one)[[2L]], c("1", "5000", "50"))
  sizes <- n_alloc(data.frame(stratum = 1:2, N = 5000), n = 50, alloc = "prop")
  expect_length(strata_rows(sizes), 3L)
  old <- options(width = 60)
  on.exit(options(old))
  long <- data.frame(stratum = strrep(c("a", "b"), 70), N = 5000, sd = 10)
  expect_no_error(capture.output(print(n_alloc(long, n = 50))))
})
