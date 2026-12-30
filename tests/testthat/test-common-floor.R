## A common floor limited to the size of the stratum
##
## Oracles: a closed form for the allocation of equal standard deviations,
## and the largest whole design of a stratum by enumeration.

floor_frame <- function(...) {
  data.frame(
    stratum = c("A", "B", "C", "D"),
    N = c(3, 20, 400, 600),
    mean = 20,
    sd = 5,
    ...
  )
}

## The largest size over whole takes and PSU counts. With `spare`, every PSU
## outside the sample keeps one unit.
largest_size <- function(N, N_1, takes, spare) {
  best <- 0
  for (take in takes) {
    for (a in seq_len(N_1)) {
      if (a * take + spare * (N_1 - a) <= N) {
        best <- max(best, a * take)
      }
    }
  }
  best
}

test_that("one number is limited to the stratum and binds in the others", {
  ## A is a census, B is at the floor, C and D share the rest as 400 to 600
  expected <- c(3, 5, 92 * 0.4, 92 * 0.6)
  fits <- list(
    argument = n_alloc(floor_frame(), n = 100, min_n_stratum = 5),
    profile = n_alloc(
      floor_frame(),
      n = 100,
      plan = svyplan(min_n_stratum = 5)
    ),
    take_all = n_alloc(
      floor_frame(take_all = c(TRUE, FALSE, FALSE, FALSE)),
      n = 100,
      min_n_stratum = 5
    )
  )
  for (name in names(fits)) {
    fit <- fits[[name]]
    expect_equal(fit$continuous$detail$.n, expected, label = name)
    expect_identical(fit$detail$.n, c(3L, 5L, 37L, 55L), label = name)
    expect_identical(fit$detail$.lower[1:2], c(3, 5), label = name)
    expect_equal(fit$params$min_n_stratum, 5, label = name)
  }
  expect_identical(
    fits$argument$detail$.bound_source[1:2],
    rep("min_n_stratum", 2)
  )

  measures <- data.frame(
    stratum = c("A", "B", "C", "D"),
    name = "y",
    mean = 20,
    sd = 5
  )
  joint <- n_alloc_joint(
    floor_frame()[c("stratum", "N")],
    measures = measures,
    objective = "y",
    budget = 100,
    min_n_stratum = 5
  )
  expect_equal(joint$continuous$detail$.n, expected, tolerance = 1e-5)
  expect_identical(as.integer(joint$detail$.n), c(3L, 5L, 37L, 55L))
})

test_that("a floor given by stratum is an error above the stratum size", {
  f <- floor_frame()
  population <- "lower bounds exceed stratum population for stratum: A"
  expect_error(n_alloc(f, n = 100, min_n_stratum = rep(5, 4)), population)
  expect_error(n_alloc(f, n = 100, min_n_stratum = c(A = 5)), population)
  expect_error(n_alloc(transform(f, min_n_stratum = 5), n = 100), population)
  expect_error(
    n_alloc_joint(
      transform(f[c("stratum", "N")], min_n_stratum = 5),
      measures = data.frame(stratum = f$stratum, name = "y", mean = 20, sd = 5),
      targets = data.frame(name = "y", cv = 0.03)
    ),
    "lower bounds exceed stratum population"
  )
})

test_that("a frame of one row keeps the origin of the floor", {
  f <- floor_frame()[1, ]
  expect_identical(n_alloc(f, n = 3, min_n_stratum = 5)$n, 3L)
  expect_error(n_alloc(f, n = 3, min_n_stratum = c(A = 5)), "exceed stratum")
  column <- transform(f, N = 8, min_n_stratum = 5)
  fit <- n_alloc(column, n = 6)
  expect_identical(n_alloc(prec_alloc(fit), n = 6)$n, 6L)
  column$N <- 3
  expect_error(n_alloc(column, n = 3), "exceed stratum")
  expect_error(prec_alloc(column, n = 3), "exceed stratum")
  fit$params$frame$N <- 3
  expect_error(prec_alloc(fit, n = 3), "exceed stratum")
})

test_that("a ceiling below a common floor is an error", {
  f <- floor_frame()
  expect_error(
    n_alloc(f, n = 12, min_n_stratum = 5, max_n_stratum = c(NA, 4, NA, NA)),
    "lower bounds exceed 'max_n_stratum'"
  )
  expect_error(
    n_alloc(
      transform(f, min_weight = c(NA, 10, NA, NA)),
      n = 100,
      min_n_stratum = 5
    ),
    "lower bounds exceed N / 'min_weight'"
  )
})

test_that("the limit is a whole size and a multiple of the step", {
  lower <- function(N, step) {
    f <- data.frame(N = c(N, 500), n_step = c(step, 1), mean = 20, sd = 5)
    n_alloc(f, n = 80, min_n_stratum = 5)$detail$.lower[1]
  }
  expect_equal(lower(3, 1), 3)
  expect_equal(lower(3.5, 1), 3)
  expect_equal(lower(3, 2), 2)
  expect_equal(lower(10, 2), 6)
  expect_error(lower(3, 4), "lower bounds exceed stratum population")
})

test_that("a cluster stratum is limited to the units of its whole designs", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(40, 4000),
    N_1 = c(3, 200),
    cost_1 = 10,
    cost_2 = 1
  )
  values <- data.frame(mean = 20, sd = 5, icc_1 = 0.05)
  measures <- cbind(data.frame(stratum = c("A", "B"), name = "y"), values)
  targets <- data.frame(name = "y", cv = 0.02)
  seen <- 0
  for (N in c(22, 40, 75)) {
    for (N_1 in c(3, 7)) {
      for (take in c(2, 5, NA)) {
        fr <- frame
        fr$N[1] <- N
        fr$N_1[1] <- N_1
        fr$take_2 <- c(take, 10)
        if (is.na(take)) {
          fr$take_2 <- NA_real_
        }
        largest_take <- floor(N / N_1)
        if (take %in% 5 && largest_take < 5) {
          next
        }
        takes <- if (is.na(take)) seq_len(largest_take) else take
        room <- largest_size(N, N_1, takes, spare = 0)
        label <- paste(N, N_1, take)
        joint <- n_alloc_joint(
          fr,
          measures = measures,
          targets = targets,
          min_n_stratum = 90
        )
        expect_equal(joint$detail$.lower[1], room, label = label)
        expect_equal(joint$detail$.n[1], room, label = label)
        expect_equal(joint$detail$.n_1[1] * joint$detail$.take_2[1], room)
        for (solution in c("integer", "continuous")) {
          back <- prec_alloc_joint(joint, solution = solution)
          expect_equal(back$bounds$.lower, joint$detail$.lower, label = label)
          expect_true(all(back$bounds$.pass), label = label)
        }

        room <- largest_size(N, N_1, takes, spare = 1)
        single <- n_alloc(
          cbind(fr, values),
          cv = 0.02,
          alloc = "optimal",
          min_n_stratum = 90
        )
        expect_equal(single$detail$.lower[1], room, label = label)
        expect_equal(single$detail$.n[1], room, label = label)
        back <- prec_alloc(single)
        expect_equal(back$detail$.lower, single$detail$.lower, label = label)
        expect_true(all(back$detail$.within_bounds), label = label)
        seen <- seen + 1
      }
    }
  }
  expect_identical(seen, 17)
})

test_that("the limit follows the takes that the allocation can use", {
  ## Cheap visits give a small optimal take in A, below N / N_1 = 10
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(75, 4000),
    N_1 = c(7, 200),
    mean = 20,
    sd = 5,
    icc_1 = 0.2,
    cost_1 = 1,
    cost_2 = 1
  )
  rule_take <- sqrt((1 - 0.2) / 0.2)
  lower <- function(alloc) {
    fit <- n_alloc(
      frame,
      n = 400,
      alloc = alloc,
      min_n_stratum = 90,
      fpc = "unit"
    )
    back <- prec_alloc(fit)
    expect_true(all(back$detail$.within_bounds), label = alloc)
    expect_equal(fit$detail$.n[1], fit$detail$.lower[1], label = alloc)
    fit$detail$.lower[1]
  }
  ## The take increases under "optimal" and follows the rule elsewhere
  expect_equal(lower("optimal"), largest_size(75, 7, 1:10, spare = 1))
  expect_equal(lower("neyman"), largest_size(75, 7, rule_take, spare = 1))
})

test_that("a free take searched by steps keeps its limit in the assessment", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(22, 4000),
    N_1 = c(3, 200),
    cost_1 = c(10, 10),
    cost_2 = 1
  )
  measures <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = 20,
    sd = 5,
    icc_1 = 0.05
  )
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = data.frame(name = "y", cv = 0.02),
    min_n_stratum = 50,
    take_2_min = 5,
    take_2_step = 5
  )
  ## The only candidate take of A is 5, because N / N_1 is below 10
  expect_identical(fit$detail$.lower[1], 15)
  for (solution in c("integer", "continuous")) {
    back <- prec_alloc_joint(fit, solution = solution)
    expect_equal(back$bounds$.lower, fit$detail$.lower)
    expect_true(all(back$bounds$.pass))
  }
})

test_that("a register stratum is limited to its census", {
  psu <- data.frame(
    stratum = rep(c("A", "B"), c(3, 40)),
    N = c(10, 12, 18, rep(100, 40))
  )
  frame <- data.frame(stratum = c("A", "B"), N = c(40, 4000), take_2 = 8)
  measures <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = 20,
    sd = 5,
    icc_1 = 0.05
  )
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = data.frame(name = "y", cv = 0.02),
    psu = psu,
    min_n_stratum = 60
  )
  expect_equal(fit$detail$.n[1], 40)
  expect_equal(fit$detail$.lower, c(40, 60))
  expect_true(all(fit$psu$.certainty[1:3]))
})

test_that("refits, predictions and trade-offs keep the common floor", {
  f <- floor_frame()
  by_hand <- pmin(5, f$N)
  common <- n_alloc(f, cv = 0.03, min_n_stratum = 5)
  given <- n_alloc(f, cv = 0.03, min_n_stratum = by_hand)
  expect_identical(common$detail$.n, given$detail$.n)
  expect_identical(n_alloc(prec_alloc(common), cv = 0.03)$n, common$n)
  grid <- data.frame(resp_rate = c(1, 0.6))
  expect_equal(predict(common, grid), predict(given, grid))
  floors <- predict(common, data.frame(min_n_stratum = c(2, 30)))
  expect_equal(
    floors$.n,
    c(
      n_alloc(f, cv = 0.03, min_n_stratum = pmin(2, f$N))$n,
      n_alloc(f, cv = 0.03, min_n_stratum = pmin(30, f$N))$n
    )
  )

  measures <- rbind(
    data.frame(stratum = f$stratum, name = "x", mean = 20, sd = 5),
    data.frame(
      stratum = f$stratum,
      name = "y",
      mean = 20,
      sd = c(5, 9, 12, 2)
    )
  )
  budgeted <- function(floor) {
    n_alloc_joint(
      f[c("stratum", "N")],
      measures = measures,
      objective = c("x", "y"),
      budget = 100,
      min_n_stratum = floor
    )
  }
  traded <- lapply(list(5, by_hand), function(floor) {
    as.data.frame(
      tradeoff_alloc(budgeted(floor), "x@.overall", "y@.overall", c(1, 0.99))
    )
  })
  expect_equal(traded[[1]], traded[[2]])
  expect_true("optimal" %in% traded[[1]]$integer_status)
})
