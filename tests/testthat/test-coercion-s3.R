## Coercion and S3 methods of results and classed numbers

## S1. as.data.frame() reads the whole sizes as.integer() reads
## Oracle: identity with as.integer(), on a real fit and on one whose
## stored whole pair sits below the size rounded up.

test_that("as.data.frame() and as.integer() read the same whole sizes", {
  x <- n_change(p = c(0.3, 0.35), moe = 0.05, ratio = 3)
  expect_identical(as.data.frame(x)$n, as.numeric(as.integer(x)))
  lowered <- x
  lowered$n <- ceiling(x$continuous$n) - c(0, 1)
  expect_identical(as.data.frame(lowered)$n, as.numeric(as.integer(lowered)))

  pw <- power_prop(p1 = 0.3, p2 = 0.4, ratio = 3)
  pw_df <- as.data.frame(pw)
  expect_identical(c(pw_df$n1, pw_df$n2), as.numeric(as.integer(pw)))
  pw$n <- ceiling(pw$continuous$n) - c(0, 1)
  pw_df <- as.data.frame(pw)
  expect_identical(c(pw_df$n1, pw_df$n2), as.numeric(as.integer(pw)))
})

## S2. A two-phase mean is one finite number
## Oracle: specification, and the message n_mean() gives at mu = 0.

test_that("a two-phase mean must be one finite number", {
  ft <- data.frame(
    stratum = c("A", "B"),
    share = c(0.4, 0.6),
    sd = c(10, 20),
    unit_cost = c(10, 10)
  )
  for (mode in list(list(budget = 2000), list(cv = 0.05))) {
    call <- function(mu) {
      do.call(n_twophase, c(list(ft, phase1_cost = 1, mean = mu), mode))
    }
    expect_error(call(c(10, 20)), "'mean' must be a numeric scalar")
    expect_error(call("a"), "'mean' must be a numeric scalar")
    expect_error(call(NA_real_), "'mean' must not be NA")
    expect_error(call(Inf), "'mean' must be finite")
  }
  expect_error(
    n_twophase(ft, phase1_cost = 1, cv = 0.05, mean = 0),
    "'cv' is undefined at 'mean' = 0"
  )
  expect_true(is.na(
    n_twophase(ft, phase1_cost = 1, budget = 2000, mean = 0)$continuous$cv
  ))
  expect_error(
    prec_twophase(ft, n_phase1 = 500, n = 100, mean = c(1, 2)),
    "'mean' must be a numeric scalar"
  )
})

## S3. Rotation lags and horizons must be finite
## Oracle: specification.

test_that("an infinite lag or horizon is an error with a clear message", {
  r <- design_rotation("2-2-2")
  expect_error(
    design_overlap(r, max_lag = Inf),
    "'max_lag' must be a finite whole number >= 1"
  )
  expect_error(
    as.data.frame(r, horizon = Inf),
    "'horizon' must be a finite whole number >= 1"
  )
  expect_error(
    plot(r, horizon = Inf),
    "'horizon' must be a finite whole number >= 1"
  )
})

## S4. [[ and as.list() read fields, as on the other classed numbers
## Oracle: identity with $, and with the documented lag lookup.

test_that("a rotation and an overlap read fields through [[ and as.list()", {
  r <- design_rotation("4-8-4")
  expect_identical(r[["life"]], r$life)
  expect_identical(r[[2]], as.double(r)[2])
  expect_identical(
    names(as.list(r)),
    c("size", "spec", "life", "in_sample", "unbroken", "equal_size")
  )
  expect_identical(as.list(r)$size, as.double(r))
  expect_identical(r$size, as.double(r))
  expect_error(r[["lifetime"]], "no field 'lifetime' in a rotation pattern")

  o <- design_overlap(r)
  expect_identical(o[["life"]], o$life)
  expect_identical(o[["12"]], o[[12]])
  expect_identical(o[[12]], as.double(o)[12])
  expect_error(o[["lifetime"]], "no field 'lifetime' in a rotation overlap")
})

## S5. Arithmetic between two classed numbers
## Oracle: the product of the bare doubles, with no warning.

test_that("arithmetic between two classed numbers returns a bare double", {
  d <- design_effect(icc = 0.05, take = 10)
  f <- design_df(n_alloc(
    data.frame(stratum = c("A", "B"), N = c(100, 200), sd = c(1, 2)),
    n = 40
  ))
  r <- design_rotation("2-2-2")
  o <- design_overlap(r)
  expect_no_warning(v <- d * f)
  expect_identical(v, as.double(d) * as.double(f))
  expect_no_warning(w <- f / d)
  expect_identical(w, as.double(f) / as.double(d))
  expect_identical(o[1:2] * r[[1]], as.double(o)[1:2] * as.double(r)[1])
  expect_no_warning(z <- d + o)
  expect_identical(z, as.double(d) + as.double(o))
})
