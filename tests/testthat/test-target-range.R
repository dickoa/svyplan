## Targets of 1 or more, which are usually percentages

frame <- data.frame(stratum = c("A", "B"), N = c(20000, 8000), p = 0.3)
measures <- data.frame(stratum = c("A", "B"), name = "x", p = 0.3)

test_that("a proportion margin of 1 or more is an error in every function", {
  hint <- "'moe' is 5, .* Give 0.05 for 5 percentage points"
  expect_error(n_prop(p = 0.3, moe = 5), hint)
  expect_error(n_prop(p = 0.3, moe = 5, plan = svyplan(deff = 2)), hint)
  expect_error(n_change(p = c(0.3, 0.4), moe = 5), hint)
  expect_error(n_pooled(p = 0.3, occasions = 3, moe = 5), hint)
  expect_error(n_multi(data.frame(p = 0.3, moe = 5)), hint)
  expect_error(n_alloc(frame, moe = 5), hint)
  expect_error(
    n_alloc_joint(
      frame[1:2],
      measures,
      targets = data.frame(name = "x", moe = 5)
    ),
    hint
  )
  expect_error(
    n_cluster(
      data.frame(p = 0.3, moe = 5, icc_1 = 0.05),
      stage_cost = c(200, 10)
    ),
    hint
  )
  expect_error(n_prop(p = 0.3, moe = 1), "Give 0.01 for 1 percentage point$")
  expect_error(n_prop(p = 0.3, moe = 100), "must be below 1$")
})

test_that("a margin of 1 or more is a target for a mean", {
  expect_silent(n_mean(var = 100, moe = 5))
  expect_silent(n_change(var = 100, moe = 5))
  expect_silent(n_multi(data.frame(sd = 10, moe = 5)))
  mixed <- data.frame(p = c(0.3, NA), sd = c(NA, 10), moe = c(0.05, 5))
  expect_silent(n_multi(mixed))
  mean_frame <- data.frame(stratum = 1:2, N = 5000, sd = 10, mean = 50)
  expect_silent(n_alloc(mean_frame, moe = 1))
  expect_silent(n_prop(p = 0.3, moe = 0.9))
})

test_that("a cv or relative margin of 1 or more gives one warning", {
  count <- function(expr) {
    seen <- character()
    withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    sum(grepl("Give 0.05 for 5%", seen, fixed = TRUE))
  }
  expect_equal(count(n_prop(p = 0.3, cv = 5)), 1)
  expect_equal(count(n_prop(p = 0.3, rmoe = 5)), 1)
  expect_equal(count(n_prop(p = 0.3, cv = 5, plan = svyplan(deff = 2))), 1)
  expect_equal(count(n_mean(sd = 10, mean = 50, cv = 5)), 1)
  expect_equal(count(n_multi(data.frame(p = 0.3, cv = 5))), 1)
  expect_equal(count(n_alloc(frame, cv = 5)), 1)
  expect_equal(count(strata_bound(1:200, n_strata = 3, cv = 5)), 1)
  expect_equal(
    count(n_cluster(p = 0.3, icc = 0.05, cv = 5, stage_cost = c(200, 10))),
    1
  )
  expect_warning(rare <- n_prop(p = 0.001, cv = 1), "Give 0.01 for 1%")
  expect_equal(as.integer(rare), 999L)
})

test_that("an achieved precision passed back is not a target of the user", {
  x <- prec_prop(0.5, 1, deff = 3)
  expect_gt(x$moe, 1)
  expect_silent(back <- n_prop(x))
  expect_equal(as.integer(back), 1L)
  expect_silent(predict(back, data.frame(deff = c(1, 3))))
  expect_error(n_prop(x, moe = 5), "Give 0.05")
  y <- prec_change(p = c(0.5, 0.5), n = 2, deff = 3)
  expect_gt(y$moe, 1)
  expect_silent(n_change(y))
})

test_that("predict() checks the targets of newdata", {
  fit <- n_prop(p = 0.3, moe = 0.05)
  expect_error(predict(fit, data.frame(moe = c(0.05, 5))), "Give 0.05")
  expect_warning(predict(fit, data.frame(cv = 5)), "Give 0.05 for 5%")
  expect_silent(predict(n_mean(var = 100, moe = 5), data.frame(moe = 4)))
})

test_that("a target is checked where the call has no function frame", {
  ## As in a data mask, the call is evaluated in an environment that belongs
  ## to no function on the stack, at several depths of the stack.
  masked <- function(moe, depth) {
    if (depth > 0L) {
      return(masked(moe, depth - 1L))
    }
    mask <- list2env(list(moe = moe), parent = globalenv())
    mask$n_prop <- n_prop
    out <- new.env()
    delayedAssign("fit", n_prop(p = 0.3, moe = moe), mask, out)
    out$fit
  }
  setTimeLimit(elapsed = 30, transient = TRUE)
  on.exit(setTimeLimit())
  for (depth in 0:4) {
    expect_equal(as.integer(masked(0.05, depth)), 323L)
    expect_error(masked(5, depth), "Give 0.05 for 5 percentage points")
  }
})

test_that("a target given inside another call is one of the user", {
  hint <- "Give 0.05 for 5 percentage points"
  expect_error(n_panel(n_prop(p = 0.3, moe = 5), retention = 0.9), hint)
  expect_error(lapply(5, function(m) n_prop(p = 0.3, moe = m)), hint)
  expect_error(do.call(n_prop, list(p = 0.3, moe = 5)), hint)
  expect_error(do.call("n_prop", list(p = 0.3, moe = 5)), hint)
})
