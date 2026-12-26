## predict() rows that leave a setting unset, and the search control

test_that("NA in df or min_cases reads as not set on every route", {
  f <- n_prop(p = 0.3, moe = 0.05)
  g <- predict(f, data.frame(df = c(NA, 20)), solution = "continuous")
  expect_equal(
    g$.n,
    c(f$continuous$n, n_prop(p = 0.3, moe = 0.05, df = 20)$continuous$n)
  )
  g <- predict(f, data.frame(min_cases = c(NA, 200)), solution = "continuous")
  expect_equal(g$.n[1], f$continuous$n)
  m <- n_mean(var = 100, mean = 50, cv = 0.05)
  expect_equal(
    predict(m, data.frame(df = NA), solution = "continuous")$.n,
    m$continuous$n
  )
  expect_equal(
    predict(prec_prop(f, solution = "continuous"), data.frame(df = NA))$.se,
    prec_prop(f, solution = "continuous")$se
  )
  mm <- n_multi(data.frame(name = "a", p = 0.3, moe = 0.05))
  want <- n_multi(data.frame(
    name = "a",
    p = 0.3,
    moe = 0.05,
    df = 20
  ))$continuous$n
  expect_equal(
    predict(mm, data.frame(df = c(NA, 20)), solution = "continuous")$.n,
    c(mm$continuous$n, want)
  )
})

test_that("a domain-searched allocation keeps its control in predict()", {
  fr <- data.frame(
    stratum = paste0("s", 1:4),
    region = c("N", "N", "S", "S"),
    N = c(5000, 8000, 3000, 6000),
    sd = c(10, 12, 9, 14),
    mean = 50
  )
  fit <- n_alloc(
    fr,
    cv = 0.05,
    domains = "region",
    alloc = "optimal",
    control = list(max_nodes = 7)
  )
  real <- n_alloc.default
  seen <- list()
  local_mocked_bindings(n_alloc.default = function(...) {
    seen[[length(seen) + 1L]] <<- list(...)$control
    real(...)
  })
  predict(fit, data.frame(cv = c(0.05, 0.06)))
  expect_length(seen, 2L)
  for (ctl in seen) {
    expect_identical(ctl$max_nodes, 7)
  }
})
