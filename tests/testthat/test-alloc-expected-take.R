## A cluster take below one expected respondent on the allocation routes

# Each rate case nets a take of 2 to 0.8 expected respondents.
take_frame <- function(rates = list(), take = 2, icc = 0.3) {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(5000, 8000),
    N_1 = c(250, 400),
    cost_1 = 100,
    cost_2 = 10
  )
  if (!is.na(take)) {
    f$take_2 <- take
  }
  for (nm in names(rates)) {
    f[[nm]] <- rates[[nm]]
  }
  f
}
take_measures <- function(icc = 0.3) {
  data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = 50,
    sd = c(10, 12),
    icc_1 = icc
  )
}
element_view <- function(f, icc = 0.3) {
  f$sd <- c(10, 12)
  f$mean <- 50
  f$icc_1 <- icc
  f
}
take_target <- data.frame(name = "y", cv = 0.05)
low_rates <- list(
  resp_rate = list(resp_rate = 0.4),
  eligibility_rate = list(eligibility_rate = 0.4),
  eligible_per_unit = list(eligible_per_unit = 0.4),
  product = list(resp_rate = 0.8, eligibility_rate = 0.5)
)
rate_label <- c(
  resp_rate = "'resp_rate' = 0.4",
  eligibility_rate = "'eligibility_rate' = 0.4",
  eligible_per_unit = "'eligible_per_unit' = 0.4",
  product = "'resp_rate \\* eligibility_rate' = 0.4"
)

test_that("a take below one respondent is an error on every fixed-take route", {
  seen <- character()
  for (nm in names(low_rates)) {
    f <- take_frame(low_rates[[nm]])
    msg <- paste0(
      "'take_2' = 2 at ",
      rate_label[[nm]],
      " in stratum 'A'.* expects 0.8 responses per unit"
    )
    expect_error(n_alloc(element_view(f), cv = 0.05), msg)
    expect_error(prec_alloc(element_view(f), n = c(200, 200)), msg)
    expect_error(n_alloc_joint(f, take_measures(), targets = take_target), msg)
    expect_error(
      prec_alloc_joint(
        f,
        n = c(200, 200),
        measures = take_measures(),
        targets = take_target
      ),
      msg
    )
    seen <- c(seen, nm)
  }
  expect_setequal(seen, names(low_rates))
})

test_that("a rate given as an argument is an error like a column", {
  f <- take_frame()
  msg <- "'take_2' = 2 at 'resp_rate' = 0.4 .* expects 0.8 responses"
  expect_error(n_alloc(element_view(f), cv = 0.05, resp_rate = 0.4), msg)
  expect_error(
    n_alloc_joint(f, take_measures(), targets = take_target, resp_rate = 0.4),
    msg
  )
  msg_e <- "'take_2' = 2 at 'eligibility_rate' = 0.4 .* expects 0.8"
  expect_error(
    n_alloc(element_view(f), cv = 0.05, eligibility_rate = 0.4),
    msg_e
  )
  expect_error(
    n_alloc_joint(
      f,
      take_measures(),
      targets = take_target,
      eligibility_rate = 0.4
    ),
    msg_e
  )
})

test_that("an intermediate stage take is netted by its own rate", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 80000),
    N_1 = c(250, 400),
    N_2 = c(2500, 4000),
    cost_1 = 100,
    cost_2 = 20,
    cost_3 = 10,
    take_2 = 2,
    take_3 = 5,
    resp_rate_2 = 0.4
  )
  e <- f
  e$sd <- c(10, 12)
  e$mean <- 50
  e$icc_1 <- 0.3
  e$icc_2 <- 0.1
  msg <- "'take_2' = 2 at 'resp_rate_2' = 0.4 in stratum 'A'"
  expect_error(n_alloc(e, cv = 0.05), msg)
  m <- take_measures()
  m$icc_2 <- 0.1
  expect_error(n_alloc_joint(f, m, targets = take_target), msg)
})

test_that("a take below one respondent is an error with a register", {
  set.seed(1)
  psu <- data.frame(
    stratum = rep(c("A", "B"), c(250, 400)),
    N = c(
      rmultinom(1, 4500, rep(1, 250)) + 2,
      rmultinom(1, 7200, rep(1, 400)) + 2
    )
  )
  for (nm in c("resp_rate", "eligibility_rate")) {
    f <- take_frame(low_rates[[nm]])
    f$N_1 <- NULL
    expect_error(
      n_alloc_joint(f, take_measures(), targets = take_target, psu = psu),
      paste0("'take_2' = 2 at ", rate_label[[nm]], " in stratum 'A' for 'y'")
    )
  }
  f <- take_frame(list(resp_rate = 0.4), take = NA)
  f$N_1 <- NULL
  expect_error(
    n_alloc_joint(
      f,
      take_measures(),
      targets = take_target,
      psu = psu,
      take_2_min = 2
    ),
    "'take_2_min' = 2 at 'resp_rate' = 0.4 in stratum 'A'"
  )
})

test_that("a free take starts at one expected respondent", {
  for (nm in names(low_rates)) {
    f <- take_frame(low_rates[[nm]], take = NA)
    f$cost_1 <- 1
    f$cost_2 <- 100
    fit <- n_alloc_joint(f, take_measures(), targets = take_target)
    # The cheapest take is the smallest allowed, and 1 / 0.4 rounds up to 3.
    expect_identical(fit$detail$.take_2, c(3, 3), info = nm)
    expect_error(
      n_alloc_joint(f, take_measures(), targets = take_target, take_2_min = 2),
      paste0("'take_2_min' = 2 at ", rate_label[[nm]])
    )
  }
  # A fixed stratum of a mixed frame is checked too.
  f <- take_frame(list(resp_rate = 0.4), take = NA)
  f$take_2 <- c(2, NA)
  expect_error(
    n_alloc_joint(f, take_measures(), targets = take_target),
    "'take_2' = 2 at 'resp_rate' = 0.4 in stratum 'A'"
  )
})

# A take of 5 at rate 0.2 is the boundary, where the factor is exactly 1.
test_that("a positive icc never lowers the size on an allowed take", {
  seen <- character()
  for (take in c(5, 6)) {
    f <- take_frame(list(resp_rate = 0.2), take = take)
    near0 <- n_alloc(element_view(f, 1e-6), cv = 0.05)$continuous$n
    pos <- n_alloc(element_view(f, 0.3), cv = 0.05)$continuous$n
    expect_true(all(pos >= near0 - 1e-8))
    j0 <- n_alloc_joint(
      f,
      take_measures(1e-6),
      targets = take_target
    )$continuous$n
    j1 <- n_alloc_joint(
      f,
      take_measures(0.3),
      targets = take_target
    )$continuous$n
    expect_true(all(j1 >= j0 - 1e-8))
    seen <- c(seen, paste("fixed", take))
  }
  f <- take_frame(list(resp_rate = 0.4), take = NA)
  f$cost_1 <- 1
  f$cost_2 <- 100
  j0 <- .quiet_lonely_psu(n_alloc_joint(
    f,
    take_measures(1e-6),
    targets = take_target
  ))
  j1 <- .quiet_lonely_psu(n_alloc_joint(
    f,
    take_measures(0.3),
    targets = take_target
  ))
  expect_gte(sum(j1$continuous$n), sum(j0$continuous$n) - 1e-8)
  seen <- c(seen, "free")
  expect_setequal(seen, c("fixed 5", "fixed 6", "free"))
})
