## The number of PSUs of multistage results, against counts made by hand

test_that("a cluster design stores its number of PSUs", {
  fit <- n_cluster(icc = 0.05, p = 0.3, cv = 0.1, stage_cost = c(200, 10))
  expect_identical(fit$n_1, as.double(fit$n[["stage_1"]]))
  expect_identical(fit$continuous$n_1, fit$continuous$n[["stage_1"]])
  three <- n_cluster(
    icc = c(0.03, 0.08),
    unit_relvar = 2,
    budget = 100000,
    stage_cost = c(1000, 200, 30)
  )
  expect_identical(three$n_1, as.double(three$n[[1]]))
})

test_that("a cluster design by domain stores and prints the total", {
  tab <- data.frame(
    name = "a",
    region = c("N", "S"),
    p = c(0.3, 0.2),
    cv = 0.1,
    icc = 0.05
  )
  fit <- n_cluster(tab, domains = "region", stage_cost = c(psu = 200, hh = 10))
  expect_identical(fit$n_1, as.double(sum(fit$domains$psu)))
  expect_identical(fit$continuous$n_1, sum(fit$continuous$domains$psu))
  out <- capture.output(print(fit))
  expect_true(sprintf("  n_1      %d", fit$n_1) %in% out)
  expect_error(as.integer(fit), "one design per domain. Use as.data.frame()")
  expect_error(as.double(fit), "one design per domain. Use as.data.frame()")
  expect_identical(sum(as.data.frame(fit)$psu), as.integer(fit$n_1))
  sized <- n_cluster(
    transform(tab, N = 50000, N_1 = 500),
    domains = "region",
    stage_cost = c(200, 10)
  )
  expect_identical(names(sized)[1:3], c("n", "n_1", "stages"))
})

test_that("a multistage allocation stores its number of PSUs", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(26000, 25500),
    N_1 = 200,
    cost_1 = 200,
    cost_2 = 10
  )
  one <- n_alloc(transform(frame, p = c(0.3, 0.2), icc_1 = 0.05), cv = 0.08)
  expect_identical(one$n_1, as.double(sum(one$detail$.n_1)))
  expect_equal(one$n_1, sum(one$detail$.n / one$detail$.take_2))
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
  expect_identical(joint$n_1, as.double(sum(joint$detail$.n_1)))
  for (fit in list(one, joint)) {
    out <- capture.output(print(fit))
    expect_true(any(grepl(sprintf("^  n_1 +%d$", fit$n_1), out)))
    expect_equal(fit$continuous$n_1, sum(fit$continuous$detail$.n_1))
  }
})

test_that("the total of a register agrees with its own counts", {
  z <- .psu_fixture()
  fit <- n_alloc_joint(
    z$frame,
    z$measures,
    targets = z$targets,
    psu = z$psu
  )
  expect_equal(fit$n_1, fit$n_psu_draw + sum(fit$psu$.certainty))
})

test_that("a design with one stage has no number of PSUs", {
  frame <- data.frame(stratum = c("A", "B"), N = c(20000, 8000), p = 0.3)
  expect_false("n_1" %in% names(n_alloc(frame, n = 100)))
  expect_false("n_1" %in% names(n_prop(p = 0.3, moe = 0.05)))
})
