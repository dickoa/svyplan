## Strata of one eligible unit
##
## Oracle (rung 1): with W_h = N_h / N, the variance of the stratified mean is
## sum_h W_h^2 S_h^2 (1 / (n_h r) - 1 / N_h), and the stratum of one unit has
## S_h = 0. Only the other strata enter the sums below.

one_unit_frame <- function(...) {
  data.frame(stratum = c("A", "B", "C"), N = c(1, 199, 300), ...)
}

one_unit_measures <- function(...) {
  data.frame(stratum = c("A", "B", "C"), name = "y", ...)
}

hand_cv <- function(mean, var, n, resp_rate = 1) {
  N <- c(1, 199, 300)
  W <- N / 500
  v <- W[-1]^2 * var * (1 / (n[-1] * resp_rate) - 1 / N[-1])
  sqrt(sum(v)) / sum(W * mean)
}

test_that("a missing sd or var of one unit is a variance of 0", {
  mu <- c(900, 40, 60)
  n <- c(1, 30, 50)
  sd <- c(NA, 12, 20)
  tables <- list(sd = list(sd = sd), var = list(var = sd^2))
  target <- data.frame(name = "y", cv = 0.05)
  seen <- character()
  for (column in names(tables)) {
    f <- do.call(one_unit_frame, c(list(mean = mu), tables[[column]]))
    m <- do.call(one_unit_measures, c(list(mean = mu), tables[[column]]))
    for (r in c(1, 0.6)) {
      expected <- hand_cv(mu, c(144, 400), n, r)
      expect_equal(prec_alloc(f, n = n, resp_rate = r)$cv, expected)
      for (rows in list(1:3, 3:1)) {
        joint <- prec_alloc_joint(
          one_unit_frame(),
          n = n,
          measures = m[rows, ],
          targets = target,
          resp_rate = r
        )
        expect_equal(joint$detail$.cv, expected)
      }
      fit <- n_alloc(f, cv = 0.03, resp_rate = r)
      size <- fit$detail$.n
      expect_equal(fit$cv, hand_cv(mu, c(144, 400), size, r))
      expect_lte(fit$cv, 0.03)
      expect_identical(size[1], 1L)
      fit <- n_alloc_joint(
        one_unit_frame(),
        measures = m,
        targets = data.frame(name = "y", cv = 0.03),
        resp_rate = r
      )
      expect_equal(
        fit$constraints$.cv,
        hand_cv(mu, c(144, 400), fit$detail$.n, r)
      )
      seen <- c(seen, paste(column, r))
    }
  }
  expect_setequal(seen, c("sd 1", "sd 0.6", "var 1", "var 0.6"))
})

test_that("a proportion in a stratum of one unit has a variance of 0", {
  p <- c(1, 0.4, 0.2)
  n <- c(1, 60, 80)
  S2 <- c(199 * 0.24 / 198, 300 * 0.16 / 299)
  f <- one_unit_frame(p = p)
  m <- one_unit_measures(p = p)
  target <- data.frame(name = "y", cv = 0.1)
  for (r in c(1, 0.6)) {
    expected <- hand_cv(p, S2, n, r)
    expect_equal(prec_alloc(f, n = n, resp_rate = r)$cv, expected)
    joint <- prec_alloc_joint(
      one_unit_frame(),
      n = n,
      measures = m,
      targets = target,
      resp_rate = r
    )
    expect_equal(joint$detail$.cv, expected)
  }
  fit <- n_alloc(f, n = 141)
  expect_equal(fit$detail$sd, c(0, sqrt(S2)))

  ## The variance of a proportion follows the eligibility rate given here
  screened <- effective_n(
    n_alloc(f, n = 141, alloc = "proportional"),
    eligibility_rate = 0.5
  )
  direct <- effective_n(
    n_alloc(f, n = 141, alloc = "proportional", eligibility_rate = 0.5)
  )
  expect_equal(as.numeric(screened), as.numeric(direct))
})

test_that("a missing sd needs one eligible unit and a finite population", {
  f <- one_unit_frame(mean = c(900, 40, 60), sd = c(NA, 12, 20))
  m <- one_unit_measures(mean = f$mean, sd = f$sd)
  target <- data.frame(name = "y", cv = 0.05)
  joint <- function(m, ...) {
    n_alloc_joint(one_unit_frame(), measures = m, targets = target, ...)
  }
  single <- "'sd' must contain non-negative finite values. Check stratum .A.*one eligible unit"
  rows <- "'measures' must give 'var' or 'sd' with 'mean'. Check 'y' in stratum .A.*one eligible unit"
  for (extra in list(list(eligible_per_unit = 3), list(fpc = "none"))) {
    expect_error(do.call(n_alloc, c(list(f, n = 80), extra)), single)
    expect_error(do.call(joint, c(list(m), extra)), rows)
  }
  expect_error(n_alloc(transform(f, N = c(2, 199, 300)), n = 80), single)

  f$sd <- c(0, 12, NA)
  expect_error(n_alloc(f, n = 80), "Check stratum .C.\\. NA is read as 0")
  expect_error(joint(transform(m, sd = f$sd)), "'y' in stratum .C.")

  ## Values that are invalid in any stratum carry no hint
  for (value in c(NaN, Inf, -1)) {
    f$sd <- c(value, 12, 20)
    expect_error(n_alloc(f, n = 80), "Check stratum .A.$")
    expect_error(joint(transform(m, sd = f$sd)))
  }
  expect_error(joint(m[names(m) != "sd"]), "exactly one of 'var'/'sd'")
})

test_that("a supplied sd is used in a stratum of one unit", {
  f <- one_unit_frame(mean = c(900, 40, 60), sd = c(60, 12, 20))
  n <- c(1, 30, 50)
  W <- f$N / 500
  v <- sum(W^2 * f$sd^2 * (1 / (n * 0.6) - 1 / f$N))
  expect_equal(prec_alloc(f, n = n, resp_rate = 0.6)$se, sqrt(v))
})

test_that("long lists of strata are shortened", {
  f <- data.frame(stratum = letters[1:8], N = 50, mean = 10, sd = NA_real_)
  expect_error(n_alloc(f, n = 80), ".e. and 3 more")
})

test_that("fixed and free takes, refits and trade-offs accept a missing sd", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(1, 4000),
    N_1 = c(1, 200),
    cost_1 = 10,
    cost_2 = 1
  )
  m <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = c(25, 20),
    sd = c(NA, 5),
    icc_1 = 0.05
  )
  zero <- transform(m, sd = c(0, 5))
  target <- data.frame(name = "y", cv = 0.03)
  for (fr in list(frame, transform(frame, take_2 = c(1, 10)))) {
    fit <- n_alloc_joint(fr, measures = m, targets = target)
    same <- n_alloc_joint(fr, measures = zero, targets = target)
    expect_identical(fit$detail$.n, same$detail$.n)
    expect_equal(fit$constraints$.cv, same$constraints$.cv)
    ## The unit in A adds no variance, so B alone gives the cv
    W <- 4000 / 4001
    alone <- prec_alloc(
      transform(
        fr[2, ],
        mean = 20,
        sd = 5,
        icc_1 = 0.05,
        take_2 = fit$detail$.take_2[2]
      ),
      n = fit$detail$.n[2]
    )
    expect_equal(
      fit$constraints$.cv,
      W * alone$se / (W * 20 + 25 / 4001),
      tolerance = 1e-6
    )
  }

  f <- one_unit_frame(mean = c(900, 40, 60), sd = c(NA, 12, 20))
  fit <- n_alloc(f, cv = 0.03)
  expect_equal(
    predict(fit, data.frame(resp_rate = 0.6))$.n,
    n_alloc(f, cv = 0.03, resp_rate = 0.6)$n
  )
  expect_equal(prec_alloc(fit)$cv, fit$cv)
  expect_output(print(summary(fit)), "Precision")

  traded <- function(sd) {
    y <- one_unit_measures(mean = f$mean, sd = sd)
    x <- transform(y, name = "x", sd = c(sd[1], 25, 9))
    budgeted <- n_alloc_joint(
      one_unit_frame(),
      measures = rbind(y, x),
      objective = c("y", "x"),
      budget = 80
    )
    tradeoff_alloc(budgeted, "y@.overall", "x@.overall", c(1, 0.97))
  }
  expect_equal(
    as.data.frame(traded(c(NA, 12, 20))),
    as.data.frame(traded(c(0, 12, 20)))
  )
})

## An empty domain in 'targets' or 'objective'

test_that("an empty domain names the value of the whole population", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(400, 600),
    region = c("n", "s")
  )
  m <- data.frame(stratum = c("A", "B"), name = "y", mean = 10, sd = 4)
  solve <- function(...) n_alloc_joint(frame, measures = m, ...)
  plain <- "'%s\\$domain' must contain non-empty values. For the whole population, use \"\\.overall\"$"
  level <- "use \"\\.overall\" with level = NA$"
  for (empty in c(NA, "")) {
    one <- data.frame(name = "y", domain = empty)
    two <- data.frame(
      name = "y",
      domain = c(empty, "region"),
      level = c(NA, "n")
    )
    expect_error(
      solve(targets = cbind(one, cv = 0.05)),
      sprintf(plain, "targets")
    )
    expect_error(solve(targets = cbind(two, cv = 0.05)), level)
    expect_error(
      solve(objective = one, budget = 100),
      sprintf(plain, "objective")
    )
    expect_error(solve(objective = two, budget = 100), level)
  }
  ## The values that the messages give
  both <- data.frame(
    name = "y",
    domain = c(".overall", "region"),
    level = c(NA, "n"),
    cv = 0.05
  )
  expect_true(all(solve(targets = both)$constraints$.pass))
})

## A column of NA is logical in R, and NaN is a failed computation, not an
## absent value.

test_that("a column of NA in 'measures' gives no statistic", {
  target <- data.frame(name = "y", cv = 0.05)
  mu <- c(900, 40, 60)
  sd <- c(NA, 12, 20)
  n <- c(1, 30, 50)
  assess <- function(...) {
    prec_alloc_joint(
      one_unit_frame(),
      n = n,
      measures = one_unit_measures(...),
      targets = target
    )$detail$.cv
  }
  solve <- function(...) {
    n_alloc_joint(
      one_unit_frame(),
      measures = one_unit_measures(...),
      targets = target
    )$detail$.n
  }
  expected <- hand_cv(mu, c(144, 400), n)
  expect_equal(assess(mean = mu, sd = sd, var = NA), expected)
  expect_equal(assess(mean = mu, sd = NA, var = sd^2), expected)
  expect_equal(assess(mean = mu, sd = sd, p = NA), expected)
  plain <- solve(mean = mu, sd = sd)
  expect_equal(solve(mean = mu, sd = NA, var = sd^2, p = NA), plain)
  p <- c(0, 0.3, 0.4)
  expect_equal(solve(mean = NA, sd = NA, p = p), solve(p = p))

  expect_error(solve(mean = mu, sd = letters[1:3]), "must be numeric")
  expect_error(solve(mean = mu, sd = NA), "Check 'y' in stratum .B., .C.")
})

test_that("a frame of one-unit strata accepts a column of NA", {
  for (column in c("sd", "var")) {
    fr <- data.frame(stratum = c("A", "B"), N = 1, mean = c(4, 7))
    fr[[column]] <- NA
    expect_warning(fit <- n_alloc(fr, cv = 0.05), "no variability")
    expect_equal(fit$detail$.n, c(1, 1))
    expect_equal(fit$cv, 0)
    expect_warning(back <- prec_alloc(fr, n = c(1, 1)), "no variability")
    expect_equal(back$cv, 0)
    fr$N <- 2
    expect_error(n_alloc(fr, cv = 0.05), "Check stratum .A., .B.")
  }
})

test_that("NaN in 'measures' is an error that names its row", {
  target <- data.frame(name = "y", cv = 0.05)
  good <- list(
    p = list(mean = c(900, 40, 60), sd = c(NA, 12, 20), p = NA_real_),
    mean = list(p = c(0, 0.3, 0.4), mean = NA_real_),
    var = list(mean = c(900, 40, 60), sd = c(1, 12, 20), var = NA_real_),
    sd = list(mean = c(900, 40, 60), var = c(1, 144, 400), sd = NA_real_)
  )
  frames <- list(
    fixed = one_unit_frame(),
    free = one_unit_frame(
      N_1 = c(1, 20, 30),
      cost_1 = 10,
      cost_2 = 1,
      icc_1 = 0.05
    )
  )
  for (column in names(good)) {
    for (at in c(1, 3)) {
      cols <- good[[column]]
      cols[[column]] <- rep_len(cols[[column]], 3)
      cols[[column]][at] <- NaN
      m <- do.call(one_unit_measures, cols)
      message <- sprintf(
        "'%s' in 'measures' must be a number or NA, not NaN. Check 'y' in stratum .%s.$",
        column,
        c("A", "B", "C")[at]
      )
      for (fr in frames) {
        expect_error(
          n_alloc_joint(fr, measures = m, targets = target),
          message
        )
      }
      expect_error(
        prec_alloc_joint(
          frames$fixed,
          n = c(1, 30, 50),
          measures = m,
          targets = target
        ),
        message
      )
    }
  }
})
