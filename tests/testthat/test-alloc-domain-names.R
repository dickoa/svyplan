## Names of the 'domains' column in n_alloc() and prec_alloc()
##
## Contract: a returned, summarized or printed domain table has the label of
## every domain. A name used by a value column of these tables is an error.

names_frame <- function(name, label = c("x", "y")) {
  fr <- data.frame(label, stratum = 1:2, N = 1000, mean = 10, sd = 4)
  names(fr)[1] <- name
  fr
}

names_calls <- function(name) {
  list(
    n = list(n = 200),
    cv = list(cv = 0.05),
    targets = list(cv = c(y = 0.04, x = 0.05)),
    floor = list(n = 200, min_n_domain = 20)
  )
}

test_that("a domain column has a name that no value column uses", {
  values <- c(
    c(".n", ".se", ".moe", ".rmoe", ".cv", ".cost", ".target", ".min_n"),
    c(".floor_binding", "population", "n", "expected_respondents", "se"),
    c("moe", "rmoe", "cv")
  )
  for (nm in values) {
    for (label in list(c("x", "y"), 1:2)) {
      fr <- names_frame(nm, label)
      for (args in names_calls(nm)[c("n", "cv", "floor")]) {
        expect_error(
          do.call(n_alloc, c(list(fr, domains = nm), args)),
          "shares a name with the columns of the domain table. Rename it",
          info = nm
        )
      }
      expect_error(
        prec_alloc(fr, n = c(50, 50), domains = nm),
        "shares a name with the columns of the domain table. Rename it",
        info = nm
      )
    }
  }
  fr <- cbind(names_frame(".target"), cv = c("a", "b"))
  expect_error(
    n_alloc(fr, n = 100, domains = c(".target", "cv")),
    "columns .\\.target., .cv. share a name .*Rename them"
  )
})

test_that("every value column of a domain table is a reserved name", {
  fr <- names_frame("dom")
  fr$unit_cost <- 2
  fr$resp_rate <- 0.8
  for (args in names_calls("dom")) {
    fit <- do.call(n_alloc, c(list(fr, domains = "dom"), args))
    for (table in list(
      fit$domains,
      fit$continuous$domains,
      summary(fit)$domains,
      prec_alloc(fit)$domains,
      summary(prec_alloc(fit))$domains
    )) {
      expect_identical(
        setdiff(names(table), .domain_value_names),
        "dom",
        info = names(args)
      )
    }
  }
})

test_that("a domain column named 'target' keeps its labels", {
  old <- options(width = 80)
  on.exit(options(old))
  fr <- names_frame("target")
  plain <- names_frame("dom")
  for (args in names_calls("target")) {
    fit <- do.call(n_alloc, c(list(fr, domains = "target"), args))
    ref <- do.call(n_alloc, c(list(plain, domains = "dom"), args))
    expect_identical(fit$domains$target, c("x", "y"))
    expect_identical(fit$continuous$domains$target, c("x", "y"))
    expect_identical(fit$domains[-1], ref$domains[-1])
    for (pair in list(
      list(fit, ref),
      list(summary(fit), summary(ref)),
      list(prec_alloc(fit), prec_alloc(ref)),
      list(summary(prec_alloc(fit)), summary(prec_alloc(ref)))
    )) {
      out <- capture.output(print(pair[[1]]))
      other <- capture.output(print(pair[[2]]))
      rows <- function(x) {
        gsub(" +", " ", trimws(grep("^ *[xy] ", x, value = TRUE)))
      }
      expect_gte(length(rows(out)), 2)
      expect_identical(rows(out), rows(other))
    }
  }
  fit <- n_alloc(fr, domains = "target", cv = c(x = 0.05, y = 0.04))
  out <- capture.output(print(fit))
  expect_true(any(grepl("^target +n +cv +cv target$", out)))
  expect_true(any(grepl("^y +91 +0.03998 +0.04$", out)))
})
