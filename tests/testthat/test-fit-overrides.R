## Naming the estimand of a fitted result as an override

test_that("each generic takes its estimand as an override on a fit", {
  f <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(
    prec_prop(f, p = 0.4, solution = "continuous")$moe,
    prec_prop(p = 0.4, n = f$n)$moe
  )
  pf <- prec_prop(f, solution = "continuous")
  expect_equal(n_prop(pf, p = 0.4)$n, n_prop(p = 0.4, moe = pf$moe)$n)

  m <- n_mean(var = 100, mu = 50, cv = 0.05)
  expect_equal(
    prec_mean(m, var = 200, solution = "continuous")$cv,
    prec_mean(var = 200, mu = 50, n = m$n)$cv
  )
  pm <- prec_mean(m, solution = "continuous")
  expect_equal(
    n_mean(pm, var = 200)$n,
    n_mean(var = 200, mu = 50, cv = pm$cv)$n
  )

  r <- n_ratio(
    r = 0.5,
    cv_num = 0.3,
    cv_den = 0.2,
    component_cor = 0.4,
    cv = 0.05
  )
  expect_equal(
    prec_ratio(r, r = 0.6, solution = "continuous")$cv,
    prec_ratio(
      r = 0.6,
      cv_num = 0.3,
      cv_den = 0.2,
      component_cor = 0.4,
      n = r$n
    )$cv
  )
  pr <- prec_ratio(r, solution = "continuous")
  expect_equal(
    n_ratio(pr, r = 0.6)$n,
    n_ratio(
      r = 0.6,
      cv_num = 0.3,
      cv_den = 0.2,
      component_cor = 0.4,
      moe = pr$moe
    )$n
  )

  ch <- n_change(var = 100, moe = 2)
  expect_equal(
    prec_change(ch, var = 200, solution = "continuous")$moe,
    prec_change(var = 200, n = ch$n)$moe
  )
  pc <- prec_change(ch, solution = "continuous")
  expect_equal(n_change(pc, var = 200)$n, n_change(var = 200, moe = pc$moe)$n)

  po <- n_pooled(var = 100, moe = 2, occasions = 3)
  expect_equal(
    prec_pooled(po, var = 200, solution = "continuous")$moe,
    prec_pooled(var = 200, n = po$n, occasions = 3)$moe
  )
  ppo <- prec_pooled(po, solution = "continuous")
  expect_equal(
    n_pooled(ppo, var = 200)$n,
    n_pooled(var = 200, moe = ppo$moe, occasions = 3)$n
  )
})

test_that("a generic without a method for a result reports it", {
  expect_error(
    power_mean(power_mean(effect = 2, var = 100), var = 200),
    "power_mean\\(\\) does not take a svyplan_power result"
  )
  expect_error(
    power_prop(power_prop(p1 = 0.3, p2 = 0.4), p1 = 0.35),
    "power_prop\\(\\) does not take a svyplan_power result"
  )
  expect_error(
    prec_prop(n_mean(var = 100, mu = 50, cv = 0.05), p = 0.4),
    "of type 'proportion'"
  )
})

test_that("one spelling of the variance replaces the fit's own", {
  m <- n_mean(var = 100, mu = 50, cv = 0.05)
  ms <- n_mean(sd = 10, mu = 50, cv = 0.05)
  expect_equal(
    prec_mean(m, sd = 12, solution = "continuous")$se,
    prec_mean(sd = 12, mu = 50, n = m$n)$se
  )
  expect_equal(
    prec_mean(ms, var = 144, solution = "continuous")$se,
    prec_mean(var = 144, mu = 50, n = ms$n)$se
  )
  ch <- n_change(var = 100, moe = 2)
  cp <- n_change(p = c(0.3, 0.35), moe = 0.05)
  expect_equal(
    prec_change(ch, sd = 12, solution = "continuous")$se,
    prec_change(sd = 12, n = ch$n)$se
  )
  expect_equal(
    prec_change(ch, p = c(0.3, 0.35), solution = "continuous")$se,
    prec_change(p = c(0.3, 0.35), n = ch$n)$se
  )
  expect_equal(
    prec_change(cp, var = 0.2, solution = "continuous")$se,
    prec_change(var = 0.2, n = cp$n)$se
  )
  # A change stored beside 'var' is implied by 'p', so it gives way too.
  cc <- n_change(var = 100, change = 5, cv = 0.2)
  expect_equal(
    prec_change(cc, p = c(0.3, 0.35), solution = "continuous")$se,
    prec_change(p = c(0.3, 0.35), n = cc$n)$se
  )
  po <- n_pooled(p = 0.3, moe = 0.05, occasions = 3)
  expect_equal(
    prec_pooled(po, var = 0.2, solution = "continuous")$se,
    prec_pooled(var = 0.2, n = po$n, occasions = 3)$se
  )
})

test_that("predict() takes 'sd' or 'var' for a mean, not both", {
  ms <- n_mean(sd = 10, mu = 50, cv = 0.05)
  expect_equal(
    predict(ms, data.frame(sd = 12), solution = "continuous")$.n,
    n_mean(var = 144, mu = 50, cv = 0.05)$n
  )
  m <- n_mean(var = 100, mu = 50, cv = 0.05)
  expect_equal(
    predict(m, data.frame(sd = 12))$.n,
    predict(m, data.frame(var = 144))$.n
  )
  expect_equal(
    predict(prec_mean(ms, solution = "continuous"), data.frame(sd = 12))$.se,
    prec_mean(sd = 12, mu = 50, n = ms$n)$se
  )
  expect_error(
    predict(ms, data.frame(sd = 10, var = 100)),
    "gives both 'var' and 'sd'"
  )
})
