frame4 <- data.frame(
  stratum = c("A", "B", "C", "D"),
  share = c(3500, 2500, 2500, 1500) / sum(c(3500, 2500, 2500, 1500)),
  sd = c(12, 25, 8, 40),
  mean = c(40, 70, 35, 90),
  unit_cost = c(2, 5, 1, 9)
)

# brute-force the constrained optimum of the VC product
vc_opt <- function(W, S, cost, c_a, A, pinned = rep(FALSE, length(W))) {
  VC <- function(nu) (A + sum(W * S^2 / nu)) * (c_a + sum(cost * W * nu))
  free <- !pinned
  p <- stats::optim(
    rep(0.5, sum(free)),
    function(p) {
      nu <- rep(1, length(W))
      nu[free] <- p
      VC(nu)
    },
    method = "L-BFGS-B",
    lower = 1e-9,
    upper = 1
  )$par
  nu <- rep(1, length(W))
  nu[free] <- p
  nu
}

test_that("the closed form attains the constrained optimum", {
  W <- frame4$share
  A <- sum(W * (frame4$mean - sum(W * frame4$mean))^2)
  fit <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  ref <- vc_opt(W, frame4$sd, frame4$unit_cost, 1, A)
  expect_equal(fit$continuous$detail$.nu, ref, tolerance = 1e-5)
})

test_that("weak stratification truncates strata one at a time", {
  # a batch-pinning implementation returns all ones here and is strictly worse
  flat <- transform(frame4, mean = c(55, 55.4, 55, 55.4))
  W <- flat$share
  A <- sum(W * (flat$mean - sum(W * flat$mean))^2)
  fit <- n_twophase(flat, phase1_cost = 1, budget = 50000)
  ref <- vc_opt(W, flat$sd, flat$unit_cost, 1, A)
  expect_equal(fit$continuous$detail$.nu, ref, tolerance = 1e-5)
  expect_false(all(fit$continuous$detail$.nu == 1))
  expect_true(any(fit$detail$take_all))
})

test_that("no between-stratum component still gives an interior optimum", {
  # A = 0 makes the multiplier infinite on the first pass; the tie-break must
  # rank on sd/sqrt(unit_cost), not on nu
  flat <- frame4[, setdiff(names(frame4), "mean")]
  W <- flat$share
  fit <- n_twophase(flat, phase1_cost = 1, budget = 50000, mean = 50)
  ref <- vc_opt(W, flat$sd, flat$unit_cost, 1, 0)
  expect_equal(fit$continuous$detail$.nu, ref, tolerance = 1e-5)
  expect_false(all(fit$continuous$detail$.nu == 1))
})

test_that("nonresponse follow-up reproduces the standard optimum", {
  for (p in list(
    list(c1 = 50, c2 = 200, th = 0.50, n1 = 828, n2 = 293, cv = 0.0382),
    list(c1 = 75, c2 = 150, th = 0.70, n1 = 949, n2 = 241, cv = 0.10)
  )) {
    nrfu <- data.frame(
      stratum = c("respondents", "nonrespondents"),
      share = c(p$th, 1 - p$th),
      sd = c(1, 1),
      unit_cost = c(0, p$c2),
      take_all = c(TRUE, FALSE)
    )
    fit <- if (p$cv == 0.10) {
      n_twophase(nrfu, phase1_cost = p$c1, cv = 0.10, mean = 1 / 3)
    } else {
      n_twophase(nrfu, phase1_cost = p$c1, budget = 100000, mean = 1)
    }
    expect_equal(
      fit$continuous$detail$.nu[2],
      sqrt(p$c1 / (p$c2 * p$th)),
      tolerance = 1e-8
    )
    expect_equal(round(fit$continuous$n[["n_phase1"]]), p$n1, tolerance = 1)
    expect_equal(round(fit$continuous$detail$.n_issued[2]), p$n2, tolerance = 1)
  }
})

test_that("cv and budget modes are inverses of each other", {
  a <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  b <- n_twophase(frame4, phase1_cost = 1, cv = a$continuous$cv)
  expect_equal(
    b$continuous$n[["n_phase1"]],
    a$continuous$n[["n_phase1"]],
    tolerance = 1e-6
  )
  expect_equal(b$continuous$cost, a$continuous$cost, tolerance = 1e-6)
  expect_equal(
    b$continuous$detail$.nu,
    a$continuous$detail$.nu,
    tolerance = 1e-8
  )
})

test_that("prec_twophase inverts n_twophase", {
  fit <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  pr <- prec_twophase(fit)
  expect_s3_class(pr, "svyplan_prec")
  expect_equal(pr$cv, fit$continuous$cv, tolerance = 1e-8)
})

test_that("the single-phase comparison is reported and can be cheaper", {
  fit <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  expect_true(is.finite(fit$single_phase$continuous$n))
  expect_true(is.logical(fit$single_phase$better))
  # an expensive screener with a useless stratifier cannot pay for itself
  useless <- transform(frame4, mean = rep(55, 4))
  lose <- n_twophase(useless, phase1_cost = 50, budget = 50000, mean = 55)
  expect_true(lose$single_phase$better)
  # a cheap screener with strong stratification does
  strong <- transform(frame4, mean = c(10, 200, 5, 400))
  win <- n_twophase(strong, phase1_cost = 0.01, budget = 50000)
  expect_false(win$single_phase$better)
})

test_that("take_all strata are pinned and cost nothing extra when free", {
  pinned <- transform(frame4, take_all = c(FALSE, TRUE, FALSE, FALSE))
  fit <- n_twophase(pinned, phase1_cost = 1, budget = 50000)
  expect_equal(fit$continuous$detail$.nu[2], 1)
  expect_true(fit$detail$take_all[2])
})

test_that("degenerate strata behave", {
  zero_sd <- transform(frame4, sd = c(12, 0, 8, 40))
  fit <- n_twophase(zero_sd, phase1_cost = 1, budget = 50000)
  # One expected phase-2 unit, nu * share * n1 = 1.
  expect_equal(
    fit$continuous$detail$.nu[2] * 0.25 * fit$continuous$n[["n_phase1"]],
    1
  )
  expect_equal(fit$detail$.n_issued[2], 1)
  free_zero_cost <- transform(frame4, unit_cost = c(2, 0, 1, 9))
  expect_equal(
    n_twophase(
      free_zero_cost,
      phase1_cost = 1,
      budget = 50000
    )$continuous$detail$.nu[2],
    1
  )
})

test_that("input validation is specific", {
  expect_error(
    n_twophase(frame4[0, ], phase1_cost = 1, budget = 1),
    "non-empty"
  )
  expect_error(n_twophase(frame4, budget = 1), "'phase1_cost' is required")
  expect_error(
    n_twophase(frame4, phase1_cost = 1),
    "exactly one of 'cv' or 'budget'"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, cv = 0.05, budget = 1),
    "exactly one of 'cv' or 'budget'"
  )
  expect_error(
    n_twophase(frame4[, c("share", "mean")], phase1_cost = 1, budget = 1),
    "must contain a 'sd', 'var', or 'p' column"
  )
  expect_error(
    n_twophase(transform(frame4, cost = 1), phase1_cost = 1, budget = 1),
    "per-stratum cost column is 'unit_cost'"
  )
  expect_error(
    n_twophase(transform(frame4, take_all = TRUE), phase1_cost = 1, budget = 1),
    "nothing is left to subsample"
  )
  expect_error(
    n_twophase(
      transform(frame4, share = c(-0.1, 0.4, 0.4, 0.3)),
      phase1_cost = 1,
      budget = 1
    ),
    "'share' must contain positive finite values"
  )
  expect_error(
    n_twophase(
      transform(frame4, share = c(0.5, 0.5, 0.5, 0.5)),
      phase1_cost = 1,
      budget = 1
    ),
    "'share' values must sum to 1"
  )
  expect_error(
    n_twophase(
      data.frame(N = c(600, 400), sd = c(10, 20), mean = c(40, 60)),
      phase1_cost = 1,
      budget = 1000
    ),
    "must contain a 'share' column summing to 1, not 'N'"
  )
  beside <- data.frame(
    share = c(0.6, 0.4),
    N = c(600, 400),
    sd = c(10, 20),
    mean = c(40, 60)
  )
  expect_error(
    n_twophase(beside, phase1_cost = 1, budget = 1000),
    "must not have an 'N' column with 'share'"
  )
  expect_error(
    prec_twophase(beside, n_phase1 = 500, n = c(50, 50)),
    "must not have an 'N' column with 'share'"
  )
  no_mean <- frame4[, setdiff(names(frame4), "mean")]
  expect_error(
    n_twophase(no_mean, phase1_cost = 1, cv = 0.05),
    "'mean' is required"
  )
})

test_that("a plan supplies defaults", {
  p <- svyplan(N = 1e6)
  fit <- n_twophase(frame4, phase1_cost = 1, budget = 50000, plan = p)
  expect_equal(fit$params$N, 1e6)
})

test_that("the two design effects enter their own components", {
  # phase1_deff multiplies the between component only
  base <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  hi1 <- n_twophase(frame4, phase1_cost = 1, budget = 50000, phase1_deff = 4)
  # a larger phase-1 deff makes the between term dearer, so subsample harder
  expect_true(all(
    hi1$continuous$detail$.nu <= base$continuous$detail$.nu + 1e-9
  ))
  expect_gt(hi1$continuous$cv, base$continuous$cv)

  # a per-stratum deff column raises that stratum's fraction
  d2 <- transform(frame4, deff = c(1, 3, 1, 1))
  hi2 <- n_twophase(d2, phase1_cost = 1, budget = 50000)
  expect_gt(
    hi2$continuous$detail$.nu[2] / hi2$continuous$detail$.nu[1],
    base$continuous$detail$.nu[2] / base$continuous$detail$.nu[1]
  )
})

test_that("the closed form with deffs attains the constrained optimum", {
  fr <- transform(frame4, deff = c(1.2, 2.5, 0.8, 1.7))
  W <- fr$share
  A <- sum(W * (fr$mean - sum(W * fr$mean))^2)
  d1 <- 2.2
  fit <- n_twophase(fr, phase1_cost = 1, budget = 50000, phase1_deff = d1)
  VC <- function(nu) {
    (d1 * A + sum(fr$deff * W * fr$sd^2 / nu)) *
      (1 + sum(fr$unit_cost * W * nu))
  }
  ref <- stats::optim(
    rep(0.5, 4),
    VC,
    method = "L-BFGS-B",
    lower = 1e-9,
    upper = 1
  )$par
  expect_equal(fit$continuous$detail$.nu, ref, tolerance = 1e-5)
})

test_that("single_deff moves only the comparator", {
  a <- n_twophase(frame4, phase1_cost = 1, budget = 50000, single_deff = 1)
  b <- n_twophase(frame4, phase1_cost = 1, budget = 50000, single_deff = 3)
  expect_equal(a$continuous$detail$.nu, b$continuous$detail$.nu)
  expect_equal(a$continuous$cv, b$continuous$cv)
  expect_gt(b$single_phase$continuous$cv, a$single_phase$continuous$cv)
  # a badly clustered comparator can flip the verdict
  expect_true(a$single_phase$better)
  expect_false(b$single_phase$better)
})

test_that("deffs default to 1 and reproduce the SRS result", {
  a <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  b <- n_twophase(
    transform(frame4, deff = 1),
    phase1_cost = 1,
    budget = 50000,
    phase1_deff = 1,
    single_deff = 1
  )
  expect_equal(a$continuous$detail$.nu, b$continuous$detail$.nu)
  expect_equal(a$continuous$cv, b$continuous$cv)
})

test_that("design effects are validated", {
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, phase1_deff = 0),
    "'phase1_deff' must be a positive finite scalar"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, single_deff = -1),
    "'single_deff' must be a positive finite scalar"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, phase1_deff = c(1, 2)),
    "'phase1_deff' must be a positive finite scalar"
  )
  expect_error(
    n_twophase(
      transform(frame4, deff = c(1, 0, 1, 1)),
      phase1_cost = 1,
      budget = 1
    ),
    "'deff' column must contain positive finite values"
  )
})

test_that("response rates divide their own component", {
  base <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  # phase-1 response inflates the between component and costs precision
  p1 <- n_twophase(frame4, phase1_cost = 1, budget = 50000, resp_rate = 0.8)
  expect_gt(p1$continuous$cv, base$continuous$cv)
  # a per-stratum phase-2 rate raises that stratum's fraction, like a deff
  r2 <- transform(frame4, resp_rate = c(1, 0.5, 1, 1))
  hi <- n_twophase(r2, phase1_cost = 1, budget = 50000)
  expect_gt(
    hi$continuous$detail$.nu[2] / hi$continuous$detail$.nu[1],
    base$continuous$detail$.nu[2] / base$continuous$detail$.nu[1]
  )
  # d/r is what enters, so a deff of 2 and a response of 0.5 coincide
  a <- n_twophase(
    transform(frame4, deff = c(1, 2, 1, 1)),
    phase1_cost = 1,
    budget = 50000
  )
  b <- n_twophase(
    transform(frame4, resp_rate = c(1, 0.5, 1, 1)),
    phase1_cost = 1,
    budget = 50000
  )
  expect_equal(a$continuous$detail$.nu, b$continuous$detail$.nu)
})

test_that("a common response rate cancels from the relative allocation", {
  base <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  same <- n_twophase(
    transform(frame4, resp_rate = 0.7),
    phase1_cost = 1,
    budget = 50000
  )
  expect_equal(
    same$continuous$detail$.nu / sum(same$continuous$detail$.nu),
    base$continuous$detail$.nu / sum(base$continuous$detail$.nu),
    tolerance = 1e-8
  )
})

test_that("phase 2 cannot outdraw the pool phase 1 classified", {
  flat <- transform(frame4, mean = c(55, 55.2, 55, 55.2))
  for (r in c(0.4, 0.6, 0.9)) {
    fit <- n_twophase(flat, phase1_cost = 1, budget = 50000, resp_rate = r)
    expect_lte(max(fit$continuous$detail$.nu), r + 1e-9)
  }
})

test_that("issued and responding are reported as separate quantities", {
  fr <- transform(frame4, resp_rate = c(0.9, 0.7, 0.85, 0.6))
  fit <- n_twophase(fr, phase1_cost = 1, budget = 50000, resp_rate = 0.8)
  expect_equal(
    fit$continuous$responding[["n_phase1"]],
    0.8 * fit$continuous$n[["n_phase1"]]
  )
  expect_equal(
    fit$continuous$detail$.n_resp,
    fr$resp_rate * fit$continuous$detail$.n_issued
  )
  expect_equal(
    fit$continuous$responding[["n_phase2"]],
    sum(fit$continuous$detail$.n_resp)
  )
  expect_true(all(fit$continuous$responding <= fit$continuous$n))
})

test_that("prec_twophase applies response and round trips", {
  fr <- transform(
    frame4,
    resp_rate = c(0.9, 0.7, 0.85, 0.6),
    deff = c(1.2, 2.5, 0.8, 1.7)
  )
  fit <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 50000,
    resp_rate = 0.8,
    phase1_deff = 2.2
  )
  pr <- prec_twophase(fit, solution = "continuous")
  expect_equal(pr$cv, fit$continuous$cv, tolerance = 1e-8)
  back <- n_twophase(pr)
  expect_equal(back$continuous$cv, fit$continuous$cv, tolerance = 1e-6)
  # ignoring response would give a different answer
  no_r <- prec_twophase(
    transform(
      fit$continuous$detail[, c("stratum", "share", "sd", "unit_cost", "deff")],
      nu = fit$continuous$detail$.nu,
      resp_rate = 1
    ),
    n_phase1 = fit$continuous$n[["n_phase1"]],
    phase1_deff = 2.2
  )
  expect_false(isTRUE(all.equal(no_r$cv, fit$continuous$cv)))
})

test_that("the single-phase comparator has a separate response rate", {
  a <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  b <- n_twophase(
    frame4,
    phase1_cost = 1,
    budget = 50000,
    single_resp_rate = 0.5
  )
  expect_equal(a$continuous$detail$.nu, b$continuous$detail$.nu)
  expect_gt(b$single_phase$continuous$cv, a$single_phase$continuous$cv)
})

test_that("response rates are validated", {
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, resp_rate = 0),
    "resp_rate"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, resp_rate = 1.5),
    "resp_rate"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, single_resp_rate = -1),
    "resp_rate"
  )
  expect_error(
    n_twophase(
      transform(frame4, resp_rate = c(1, 0, 1, 1)),
      phase1_cost = 1,
      budget = 1
    ),
    "'resp_rate' column must contain values in \\(0, 1\\]"
  )
})

test_that("nonresponse follow-up is unaffected by the defaults", {
  theta <- 0.5
  nrfu <- data.frame(
    stratum = c("respondents", "nonrespondents"),
    share = c(theta, 1 - theta),
    sd = c(1, 1),
    unit_cost = c(0, 200),
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(nrfu, phase1_cost = 50, budget = 100000, mean = 1)
  expect_equal(
    fit$continuous$detail$.nu[2],
    sqrt(50 / (200 * theta)),
    tolerance = 1e-8
  )
  expect_equal(unname(fit$continuous$responding), unname(fit$continuous$n))
})

test_that("fixing n_phase1 keeps the shares and moves only the scale", {
  free <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  for (na in c(8000, 20000, 30000)) {
    fx <- n_twophase(frame4, phase1_cost = 1, budget = 50000, n_phase1 = na)
    expect_equal(fx$continuous$n[["n_phase1"]], na)
    if (!all(fx$continuous$detail$.nu == 1)) {
      expect_equal(
        fx$continuous$detail$.nu / sum(fx$continuous$detail$.nu),
        free$continuous$detail$.nu / sum(free$continuous$detail$.nu),
        tolerance = 1e-8
      )
    }
  }
})

test_that("the free optimum is the best member of the fixed family", {
  free <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  for (na in c(0.6, 0.85, 1.2, 1.6) * free$continuous$n[["n_phase1"]]) {
    fx <- n_twophase(
      frame4,
      phase1_cost = 1,
      budget = 50000,
      n_phase1 = round(na)
    )
    expect_gte(fx$continuous$cv, free$continuous$cv - 1e-9)
  }
})

test_that("fixed n_phase1 with a cv target meets it and reports the cost", {
  fx <- n_twophase(frame4, phase1_cost = 1, cv = 0.006, n_phase1 = 20000)
  expect_equal(fx$continuous$cv, 0.006, tolerance = 1e-8)
  expect_equal(fx$continuous$n[["n_phase1"]], 20000)
  expect_true(is.finite(fx$continuous$cost))
})

test_that("fixed n_phase1 has its own two feasibility errors", {
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 50000, n_phase1 = 60000),
    "budget does not reach phase 2"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, cv = 0.0001, n_phase1 = 8000),
    "target 'cv' is out of reach"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1, n_phase1 = 1e9, N = 1e6),
    "exceeds the population size"
  )
})

test_that("the whole-unit design respects budget, pool and target", {
  b <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  expect_true(all(
    b$detail$.n_issued == floor(b$detail$.n_issued)
  ))
  expect_lte(b$cost, 50000)
  expect_lte(b$n[["n_phase2"]], b$n[["n_phase1"]])
  # cv mode rounds up, so the integer design must not miss the target
  cvfit <- n_twophase(frame4, phase1_cost = 1, cv = 0.006)
  expect_lte(cvfit$cv, 0.006 + 1e-9)
  # the pool bounds every stratum
  r <- n_twophase(frame4, phase1_cost = 1, budget = 50000, resp_rate = 0.6)
  expect_true(all(
    r$detail$.n_issued <= floor(0.6 * r$detail$share * r$n[["n_phase1"]])
  ))
})

test_that("the assurance issue is the smallest that clears the level", {
  # The grid reaches below a level of a half and up to a response rate of
  # 0.99, the two places where the expected count is not the right place to
  # start looking: below a half the answer sits under it, and at a high rate
  # the expected count itself overshoots.
  for (r in c(0.05, 0.5, 0.7, 0.9, 0.99, 1)) {
    for (m in c(1, 2, 20, 100, 500)) {
      for (lvl in c(0.01, 0.1, 0.49, 0.5, 0.51, 0.8, 0.95, 0.999)) {
        g <- svyplan:::.assure_size(m, r, lvl)
        expect_gte(stats::pbinom(m - 1, g, r, lower.tail = FALSE), lvl)
        expect_lt(stats::pbinom(m - 1, g - 1, r, lower.tail = FALSE), lvl)
        # Never fewer issued than the respondents required.
        expect_gte(g, m)
      }
    }
  }
  expect_equal(svyplan:::.assure_size(0, 0.5, 0.9), 0)
  # Two cases the walk from the expected count got wrong.
  expect_equal(svyplan:::.assure_size(100, 0.64, 0.1), 144)
  expect_equal(svyplan:::.assure_size(2, 0.99, 0.8), 2)
  # A rate shorter than the counts is recycled rather than read as NA.
  expect_equal(
    svyplan:::.assure_size(c(10, 20), 0.5, 0.9),
    c(
      svyplan:::.assure_size(10, 0.5, 0.9),
      svyplan:::.assure_size(20, 0.5, 0.9)
    )
  )
})

test_that("assurance inflates issue over the expectation and costs more", {
  fr <- transform(frame4, resp_rate = c(0.6, 0.8, 0.7, 0.9))
  fit <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 50000,
    resp_rate = 0.75,
    assurance = 0.9
  )
  o <- fit
  expect_true(all(o$assured >= o$detail$.n_issued))
  expect_gt(o$assured_cost, o$cost)
  # and it really does clear the level for the respondents planned on
  need <- ceiling(o$detail$.n_issued * fr$resp_rate)
  expect_true(all(
    stats::pbinom(need - 1, o$assured, fr$resp_rate, lower.tail = FALSE) >= 0.9
  ))
  # absent by default
  expect_null(
    n_twophase(fr, phase1_cost = 1, budget = 50000)$assured
  )
})

test_that("assurance is validated", {
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1e5, assurance = 0),
    "'assurance' must be a probability"
  )
  expect_error(
    n_twophase(frame4, phase1_cost = 1, budget = 1e5, assurance = 1),
    "'assurance' must be a probability"
  )
})

test_that("the phase-1 correction applies component by component", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = 1,
    nu = c(0.3, 0.5)
  )
  W <- fr$share
  A <- sum(W * (fr$mean - sum(W * fr$mean))^2)
  mu <- sum(W * fr$mean)
  for (N in c(1000, 2000, 10000)) {
    for (n1 in c(200, 500, 900)) {
      ref <- A *
        (1 / n1 - 1 / N) +
        sum(W * fr$sd^2 * (1 / (fr$nu * n1) - 1 / N))
      got <- prec_twophase(fr, n_phase1 = n1, N = N)
      expect_equal(got$se, sqrt(ref), tolerance = 1e-10)
      expect_equal(got$cv, sqrt(ref) / mu, tolerance = 1e-10)
    }
  }
})

test_that("a phase-1 census keeps the variance phase 2 still has to measure", {
  # phase 1 fixes the stratum weights, phase 2 still sees half of each stratum
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(60, 40) / sum(c(60, 40)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = 1,
    nu = c(0.5, 0.5)
  )
  W <- fr$share
  N_h <- c(60, 40)
  n2 <- fr$nu * N_h
  ref <- sum(W^2 * (1 - n2 / N_h) * fr$sd^2 / n2)
  got <- prec_twophase(fr, n_phase1 = 100, N = 100)
  expect_equal(got$se, sqrt(ref), tolerance = 1e-10)
  expect_gt(got$cv, 0)
  # and a census that also measures everything is exactly zero-variance
  full <- transform(fr, nu = c(1, 1))
  expect_equal(prec_twophase(full, n_phase1 = 100, N = 100)$se, 0)
})

test_that("fixed n_phase1 in budget mode pays for the take-all strata first", {
  fr <- data.frame(
    stratum = c("pin", "free"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = c(1, 1),
    mean = c(1, 2),
    unit_cost = c(100, 1),
    take_all = c(TRUE, FALSE)
  )
  expect_error(
    n_twophase(fr, phase1_cost = 1, budget = 200, n_phase1 = 100),
    "measuring the take-all strata"
  )
  # the budget that clears the mandatory cost does return a usable design
  fit <- n_twophase(fr, phase1_cost = 1, budget = 6000, n_phase1 = 100)
  expect_true(all(fit$continuous$detail$.nu > 0))
  expect_true(all(fit$continuous$detail$.n_issued > 0))
  expect_true(all(fit$detail$.n_issued >= 0))
  expect_gt(fit$continuous$n[["n_phase2"]], 0)
})

test_that("fixed n_phase1 in cv mode counts the residual of pinned strata", {
  fr <- data.frame(
    stratum = c("pin", "free"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = c(100, 1),
    mean = c(1, 1),
    unit_cost = 1,
    take_all = c(TRUE, FALSE)
  )
  # cv 0.1 is unreachable: the pinned stratum alone leaves cv near 7
  expect_error(
    n_twophase(fr, phase1_cost = 1, cv = 0.1, n_phase1 = 100, mean = 1),
    "target 'cv' is out of reach"
  )
  # a reachable target is still met
  expect_warning(
    fit <- n_twophase(fr, phase1_cost = 1, cv = 8, n_phase1 = 100, mean = 1),
    "'cv' is 8, or 800%"
  )
  expect_lte(fit$continuous$cv, 8 * (1 + 1e-6))
})

test_that("integerization does not strand a stratum it can afford", {
  fr <- data.frame(
    stratum = c("bulk", "mid", "thin"),
    share = c(600, 380, 20) / sum(c(600, 380, 20)),
    sd = c(30, 15, 0.6),
    mean = c(50, 52, 60),
    unit_cost = c(1, 1, 3)
  )
  # the buy-back scores a first unit against an infinite term, not a zero gain
  fit <- n_twophase(fr, phase1_cost = 1, budget = 204)
  expect_true(all(fit$detail$.n_issued > 0))
  expect_true(is.finite(fit$cv))
  expect_lte(fit$cost, 204)
})

test_that("a stratum the phase-1 pool cannot reach is reported, not hidden", {
  fr <- data.frame(
    stratum = c("large", "tiny"),
    share = c(999, 1) / sum(c(999, 1)),
    sd = c(10, 10),
    mean = c(50, 80),
    unit_cost = 1
  )
  expect_warning(
    fit <- n_twophase(fr, phase1_cost = 1, budget = 100),
    "rounds to zero units in 'tiny'"
  )
  expect_equal(fit$detail$.n_issued[2], 0)
  expect_true(is.infinite(fit$cv))
})

test_that("a stratum with no variance the pool cannot reach is reported", {
  # Its mean is still to be observed, so an empty pool leaves the design as
  # unestimable as it does for a stratum with variance.
  fr <- data.frame(
    stratum = c("a", "b"),
    share = c(999, 1) / sum(c(999, 1)),
    sd = c(10, 0),
    mean = c(50, 80),
    unit_cost = 1
  )
  expect_warning(
    fit <- n_twophase(fr, phase1_cost = 1, budget = 100),
    "rounds to zero units in 'b'"
  )
  expect_equal(fit$detail$.n_issued[2], 0)
  expect_true(is.infinite(fit$cv))
  expect_true(is.finite(fit$continuous$cv))
})

test_that("take_all errors on numbers that are not 0 or 1", {
  legacy <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    sd = c(1, 2),
    take_all = c(2, 0)
  )
  expect_error(n_alloc(legacy, n = 150, alloc = "neyman"), "must be logical")
  two_phase <- data.frame(
    stratum = c("A", "B"),
    share = c(100, 100) / sum(c(100, 100)),
    sd = c(1, 2),
    mean = c(10, 10),
    unit_cost = 1,
    take_all = c(2, 0)
  )
  expect_error(
    n_twophase(two_phase, phase1_cost = 1, budget = 300),
    "must be logical"
  )
  # 0/1 and logical both still work
  ok <- transform(legacy, take_all = c(1, 0))
  expect_true(n_alloc(ok, n = 150, alloc = "neyman")$detail$take_all[1])
  ok2 <- transform(legacy, take_all = c(TRUE, FALSE))
  expect_true(n_alloc(ok2, n = 150, alloc = "neyman")$detail$take_all[1])
})

test_that("the precision inverse rebuilds the same problem", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = c(2, 3)
  )

  # a fixed phase-1 size survives the round trip
  fixed <- n_twophase(
    frame,
    phase1_cost = 1,
    cv = 0.08,
    n_phase1 = 500,
    mean = 58
  )
  back <- n_twophase(prec_twophase(fixed, solution = "continuous"))
  expect_equal(back$continuous$n, fixed$continuous$n)
  expect_equal(back$continuous$cv, fixed$continuous$cv)
  expect_equal(back$continuous$cost, fixed$continuous$cost)
  expect_equal(back$continuous$detail$.nu, fixed$continuous$detail$.nu)
  expect_equal(back$params$n_phase1_fixed, 500)

  # so do the take-all set, the assurance level and the comparator
  pinned <- transform(frame, take_all = c(TRUE, FALSE))
  full <- suppressWarnings(
    n_twophase(
      pinned,
      phase1_cost = 1,
      budget = 20000,
      assurance = 0.9,
      single_deff = 2.5,
      resp_rate = 0.9
    )
  )
  inverse <- suppressWarnings(n_twophase(
    prec_twophase(full, solution = "continuous")
  ))
  expect_equal(inverse$params$take_all, c(TRUE, FALSE))
  expect_equal(inverse$params$assurance, 0.9)
  expect_equal(inverse$params$single_deff, 2.5)
  expect_equal(inverse$continuous$detail$.nu, full$continuous$detail$.nu)
  expect_equal(inverse$continuous$n, full$continuous$n)

  # and the caller can still ask for the other mode
  by_budget <- suppressWarnings(
    n_twophase(prec_twophase(full), budget = 20000)
  )
  expect_equal(by_budget$continuous$n, full$continuous$n)
})

test_that("a fully pinned frame is priced but not allocated", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = c(2, 3),
    take_all = c(TRUE, TRUE)
  )
  expect_error(
    n_twophase(frame, phase1_cost = 1, budget = 1e4),
    "nothing is left to subsample"
  )
  # evaluating one is well defined
  priced <- prec_twophase(transform(frame, nu = c(1, 1)), n_phase1 = 200)
  expect_true(is.finite(priced$cv))
  expect_gt(priced$cv, 0)
})

test_that("assurance reports a phase-2 issue the phase-1 pool cannot supply", {
  frame <- data.frame(
    stratum = LETTERS[1:3],
    share = c(100, 100, 100) / sum(c(100, 100, 100)),
    sd = c(10, 12, 14),
    mean = c(50, 55, 60),
    unit_cost = 2,
    resp_rate = 0.8
  )
  expect_warning(
    fit <- n_twophase(
      frame,
      phase1_cost = 1,
      budget = 500,
      resp_rate = 0.9,
      assurance = 0.95
    ),
    "exceeds the pool phase 1 supplies"
  )
  expect_true(any(fit$assured > fit$pool))

  # a design that leaves headroom in the pool does not warn
  costly <- transform(frame, unit_cost = 50)
  expect_silent(
    ok <- n_twophase(
      costly,
      phase1_cost = 1,
      budget = 5000,
      resp_rate = 0.9,
      assurance = 0.95
    )
  )
  expect_true(all(ok$assured <= ok$pool))
})

test_that("svyplan can store the two-phase screening cost", {
  plan <- svyplan(phase1_cost = 1, N = 1e5)
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = c(2, 3)
  )
  fit <- n_twophase(frame, budget = 5000, plan = plan)
  expect_equal(fit$params$phase1_cost, 1)
  expect_error(svyplan(phase1_cost = -1), "phase1_cost")
})

test_that("a two-phase scenario equals a direct refit", {
  f <- n_twophase(frame4, phase1_cost = 1, budget = 5000)
  grid <- predict(f, data.frame(budget = c(5000, 6000)))
  expect_equal(grid$.n_issued[[1]], f$detail$.n_issued)
  direct <- n_twophase(frame4, phase1_cost = 1, budget = 6000)
  expect_equal(grid$.n_issued[[2]], direct$detail$.n_issued)
  expect_equal(grid$.cv[2], direct$cv)
})

test_that("the census term includes design effects but not response", {
  # issuing phase 2 to everyone still leaves the variance nonresponse costs
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(60, 40) / sum(c(60, 40)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = 1,
    nu = 1,
    resp_rate = 0.8
  )
  W <- fr$share
  mu <- sum(W * fr$mean)
  reference <- sum(W * fr$sd^2 * (1 / (fr$resp_rate * fr$nu) - 1)) / 100

  got <- prec_twophase(fr, n_phase1 = 100, N = 100)
  expect_equal(got$se, sqrt(reference), tolerance = 1e-10)
  expect_equal(got$cv, sqrt(reference) / mu, tolerance = 1e-10)

  # complete response and complete measurement is still exactly zero
  expect_equal(
    prec_twophase(transform(fr, resp_rate = 1), n_phase1 = 100, N = 100)$se,
    0
  )

  # a phase-1 census that classified only 80% of units cannot carry more than
  # 80% into phase 2, and what it misses stays in the variance
  partial <- transform(fr[, setdiff(names(fr), "resp_rate")], nu = 0.8)
  total <- sum(W * (fr$mean - mu)^2) + sum(W * fr$sd^2)
  expect_equal(
    prec_twophase(partial, n_phase1 = 100, N = 100, resp_rate = 0.8)$se,
    sqrt(total * (1 / 0.8 - 1) / 100),
    tolerance = 1e-10
  )

  # a target under the response-limited floor is refused
  alloc <- fr[, setdiff(names(fr), "nu")]
  expect_error(
    n_twophase(alloc, phase1_cost = 1, cv = 0.01, n_phase1 = 100, N = 100),
    "out of reach"
  )
})

test_that("the single-phase comparator uses the same census correction", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(60, 40) / sum(c(60, 40)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = 1
  )
  W <- fr$share
  mu <- sum(W * fr$mean)
  total <- sum(W * (fr$mean - mu)^2) + sum(W * fr$sd^2)

  # issued to the whole frame at 80% response: not a census of the outcome
  single <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 1e6,
    N = 100,
    single_resp_rate = 0.8
  )$single_phase
  expect_equal(single$n, 100)
  expect_equal(
    single$cv,
    sqrt(total * (1 / 0.8 - 1) / 100) / mu,
    tolerance = 1e-10
  )

  # a comparator that cannot reach the target is capped at N, reports the
  # cv a census of the frame would give, and does not win on cost alone
  hard <- n_twophase(
    fr,
    phase1_cost = 5,
    cv = 0.012,
    N = 1000,
    single_resp_rate = 0.3,
    single_cost = 0.001
  )
  expect_equal(hard$single_phase$continuous$n, 1000)
  expect_false(hard$single_phase$reaches_target)
  expect_gt(hard$single_phase$continuous$cv, 0.012)
  expect_lt(hard$single_phase$continuous$cost, hard$continuous$cost)
  expect_false(hard$single_phase$better)
})

test_that("the corrected comparator can change the design verdict", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(10, 20),
    mean = c(50, 52),
    unit_cost = 1
  )
  fit <- n_twophase(
    fr,
    phase1_cost = 0.5,
    budget = 600,
    N = 1000,
    single_resp_rate = 0.5
  )
  # reusing var_unit as the census term reported cv 0.01068 here and handed
  # the verdict to the single-phase design; the correct figure is above the
  # two-phase design's own
  expect_gt(fit$single_phase$continuous$cv, fit$continuous$cv)
  expect_false(fit$single_phase$better)
})

test_that("the two-phase variance is non-negative before it is clamped", {
  grid <- expand.grid(
    N = c(Inf, 400, 1000),
    n1 = c(50, 200, 400),
    r1 = c(1, 0.7),
    r2 = c(1, 0.6),
    nu = c(0.3, 1),
    d1 = c(1, 2),
    d2 = c(1, 1.5)
  )
  grid <- grid[grid$n1 <= grid$N & grid$nu <= grid$r1, ]
  expect_gt(nrow(grid), 20)
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    fr <- data.frame(
      stratum = c("A", "B"),
      share = c(60, 40) / sum(c(60, 40)),
      sd = c(10, 20),
      mean = c(50, 70),
      unit_cost = 1,
      nu = g$nu,
      deff = g$d2,
      resp_rate = g$r2
    )
    got <- prec_twophase(
      fr,
      n_phase1 = g$n1,
      N = g$N,
      resp_rate = g$r1,
      phase1_deff = g$d1
    )
    W <- fr$share
    A <- sum(W * (fr$mean - sum(W * fr$mean))^2)
    var_unit <- g$d1 * A / g$r1 + sum(g$d2 / g$r2 * W * fr$sd^2 / g$nu)
    var_pop <- g$d1 * A + sum(g$d2 * W * fr$sd^2)
    raw <- var_unit / g$n1 - if (is.infinite(g$N)) 0 else var_pop / g$N
    expect_gte(raw, -1e-9)
    expect_equal(got$se, sqrt(max(raw, 0)), tolerance = 1e-10)
  }
})

test_that("prec_twophase errors on a phase-2 issue above the pool", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(60, 40) / sum(c(60, 40)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = 1,
    nu = c(0.9, 0.9)
  )
  expect_error(
    prec_twophase(fr, n_phase1 = 100, N = 1000, resp_rate = 0.8),
    "cannot exceed the classified fraction"
  )
  # exactly at the classification rate is allowed, as is the default
  expect_s3_class(
    prec_twophase(
      transform(fr, nu = c(0.8, 0.8)),
      n_phase1 = 100,
      N = 1000,
      resp_rate = 0.8
    ),
    "svyplan_prec"
  )
  expect_s3_class(prec_twophase(fr, n_phase1 = 100, N = 1000), "svyplan_prec")
})

test_that("take_all pins at the classification rate, not at one", {
  fr <- data.frame(
    stratum = c("pin", "free"),
    share = c(60, 40) / sum(c(60, 40)),
    sd = c(10, 1),
    mean = c(50, 70),
    unit_cost = c(1, 100),
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(fr, phase1_cost = 1, budget = 1000, resp_rate = 0.8)
  expect_equal(fit$continuous$detail$.nu[1], 0.8)
  # with full classification the two readings coincide
  full <- n_twophase(fr, phase1_cost = 1, budget = 1000)
  expect_equal(full$continuous$detail$.nu[1], 1)
})

test_that("two-phase stratum labels identify one stratum each", {
  fr <- data.frame(
    stratum = c("A", "A"),
    share = c(60, 40) / sum(c(60, 40)),
    sd = c(10, 20),
    mean = c(50, 70),
    unit_cost = 1
  )
  expect_error(n_twophase(fr, phase1_cost = 1, budget = 1000), "must be unique")
  expect_error(
    n_twophase(
      transform(fr, stratum = c("A", NA)),
      phase1_cost = 1,
      budget = 1000
    ),
    "missing or empty"
  )
  expect_error(
    n_twophase(
      transform(fr, stratum = c("A", " ")),
      phase1_cost = 1,
      budget = 1000
    ),
    "missing or empty"
  )
  # omitted labels fall back to unambiguous row numbers
  bare <- n_twophase(
    fr[, setdiff(names(fr), "stratum")],
    phase1_cost = 1,
    budget = 1000
  )
  expect_equal(bare$detail$stratum, c("1", "2"))
})

test_that("stratum means that cancel do not pass for a usable 'mean'", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(5000, 5000) / sum(c(5000, 5000)),
    sd = c(2, 2),
    mean = c(0.1, -0.1),
    unit_cost = c(2, 2)
  )
  expect_error(
    n_twophase(f, phase1_cost = 1, cv = 0.05),
    "'cv' is undefined at 'mean' = 0"
  )
  # an explicit 'mean' is the user's own number and is used as given
  expect_s3_class(
    n_twophase(f, phase1_cost = 1, cv = 0.05, mean = 3),
    "svyplan_twophase"
  )
})

test_that("a two-phase assurance level prints as itself", {
  fr <- data.frame(
    share = c(1000, 2000) / sum(c(1000, 2000)),
    sd = c(10, 15),
    mean = c(5, 8),
    unit_cost = c(2, 3)
  )
  out <- capture.output(print(
    n_twophase(fr, phase1_cost = 1, cv = 0.05, assurance = 0.999)
  ))
  expect_true(any(grepl("^  assurance +0.999: issue", out)))
  expect_false(any(grepl("assurance +1:", out)))
})

## TP-print. The printed block is the design as it would be fielded

.tp_frame <- function() {
  data.frame(
    stratum = c("A", "B", "C", "D"),
    share = c(3500, 2500, 2500, 1500) / sum(c(3500, 2500, 2500, 1500)),
    sd = c(12, 25, 8, 40),
    mean = c(40, 70, 35, 90),
    unit_cost = c(2, 5, 1, 9)
  )
}

test_that("print shows one reading of the design, not two", {
  plan <- n_twophase(.tp_frame(), phase1_cost = 1, budget = 50000)
  out <- capture.output(print(plan))
  expect_length(out, 14L)
  expect_lt(max(nchar(out)), 80L)
  # The continuous optimum and the fielded design differ by a unit or two and
  # report the same cv, so only the fielded one is printed.
  expect_false(any(grepl("^issued:", out)))
  expect_false(any(grepl("n_issued", out, fixed = TRUE)))
  expect_false(any(grepl("^---$", out)))
  expect_identical(
    out[2:3],
    sprintf(
      c("  n_phase1      %d", "  n_phase2      %d"),
      plan$n
    )
  )
  expect_length(grep("^  single phase ", out), 1L)
  expect_false(any(grepl("summary()", out, fixed = TRUE)))
})

test_that("every printed count is on the fielded path", {
  frame <- transform(.tp_frame(), resp_rate = c(0.8, 0.75, 0.9, 0.7))
  plan <- n_twophase(frame, phase1_cost = 1, budget = 50000)
  issued <- plan$detail$.n_issued
  # The header sizes, the stratum takes and the responding counts must all
  # reconcile: a responding figure read off the continuous design is a number
  # nothing else in the block adds up to.
  expect_identical(sum(issued), unname(plan$n[["n_phase2"]]))
  rows <- svyplan:::.twophase_strata_rows(plan)
  expect_identical(rows$n, format(issued))
  expect_identical(
    rows$`expected resp.`,
    sprintf("%.1f", issued * plan$detail$resp_rate)
  )
  expect_match(
    svyplan:::.twophase_yield_entry(plan),
    sprintf(
      "%.1f in phase 2",
      sum(issued * plan$detail$resp_rate)
    ),
    fixed = TRUE
  )
  expect_false(isTRUE(all.equal(
    plan$continuous$detail$.n_issued,
    plan$detail$.n_issued
  )))
})

test_that("the conditional blocks all survive the cut", {
  frame <- transform(
    .tp_frame(),
    resp_rate = c(0.8, 0.75, 0.9, 0.7),
    deff = c(1.2, 1.1, 1.3, 1.5)
  )
  out <- capture.output(print(
    n_twophase(
      frame,
      phase1_cost = 1,
      budget = 50000,
      assurance = 0.9,
      fixed_cost = 5000
    )
  ))
  expect_true(any(grepl("^  expected respondents ", out)))
  expect_true(any(grepl("fixed_cost = 5000", out, fixed = TRUE)))
  expect_true(any(grepl("^  assurance +0.9: issue", out)))
  expect_match(out[which(out == "Strata") + 1L], "expected resp\\.$")
  expect_lt(max(nchar(out)), 80L)
  sout <- capture.output(print(summary(n_twophase(
    frame,
    phase1_cost = 1,
    budget = 50000,
    assurance = 0.9,
    fixed_cost = 5000
  ))))
  expect_match(sout[which(sout == "Strata") + 1L], " deff +resp_rate ")
})

test_that("summary keeps the whole operational record", {
  f <- data.frame(
    stratum = c("a", "b"),
    share = c(0.4, 0.6),
    sd = c(10, 4),
    mean = c(5, 8),
    unit_cost = c(3, 2),
    resp_rate = c(0.7, 0.8)
  )
  plan <- suppressWarnings(n_twophase(
    f,
    phase1_cost = 1,
    budget = 2000,
    N = 10000,
    assurance = 0.9,
    min_n_stratum = c(20, 20),
    screening_assurance = 0.9
  ))
  expect_identical(summary(plan)$n, plan$n)
  expect_true(all(
    c("status", "search", "assured_feasible", "screening") %in%
      names(summary(plan)$plan)
  ))
})

test_that("summary reports the continuous solution and the comparator", {
  plan <- n_twophase(.tp_frame(), phase1_cost = 1, budget = 50000)
  sm <- summary(plan)
  expect_s3_class(sm, "summary.svyplan_twophase")
  expect_identical(sm$plan, plan)
  expect_identical(sm$n, plan$n)
  expect_identical(sm$continuous, plan$continuous)
  expect_identical(sm$single_phase, plan$single_phase)
  ## The table is numeric and gives both solutions side by side.
  d <- sm$detail
  expect_true(all(vapply(d[setdiff(names(d), "stratum")], is.numeric, NA)))
  expect_false("n_int" %in% names(d))
  expect_identical(d$nu_continuous, plan$continuous$detail$.nu)
  expect_identical(d$nu_integer, plan$detail$.nu)
  expect_identical(d$n_continuous, plan$continuous$detail$.n_issued)
  expect_identical(d$n_integer, plan$detail$.n_issued)
  n1 <- plan$n[["n_phase1"]]
  expect_equal(d$nu_integer, d$n_integer / (d$share * n1), tolerance = 1e-12)
  out <- capture.output(print(sm))
  expect_match(
    out[which(out == "Integer and continuous solutions") + 1L],
    "continuous$"
  )
  expect_true("Single-phase comparator" %in% out)
  ## In budget mode the comparator spends the same budget, so no target
  ## clause is printed. In cv mode it states whether the comparator meets it.
  verdict <- grep("^  verdict ", out, value = TRUE)
  expect_length(verdict, 1L)
  expect_false(grepl("target", verdict))
  cv_out <- capture.output(
    print(summary(n_twophase(.tp_frame(), phase1_cost = 1, cv = 0.02)))
  )
  expect_true(any(grepl(
    "is better, and the comparator reaches",
    cv_out,
    fixed = TRUE
  )))
})

## prec_twophase() returned $moe as a hardcoded NA while $se was finite, so
## the promised half-width was never reported. See the \value section.

test_that("prec_twophase reports the half-width its own se implies", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(6000, 4000) / sum(c(6000, 4000)),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5),
    nu = c(0.4, 0.6)
  )
  r <- prec_twophase(frame, n_phase1 = 2000, phase1_cost = 1)

  expect_true(is.finite(r$se))
  expect_true(is.finite(r$moe))
  expect_true(is.finite(r$rmoe))
  expect_equal(r$moe, qnorm(0.975) * r$se, tolerance = 1e-12)
  expect_equal(r$rmoe, r$moe / r$params$mean, tolerance = 1e-12)
  expect_equal(r$cv, r$se / r$params$mean, tolerance = 1e-8)
})

test_that("prec_twophase alpha changes the margin and not the se", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(6000, 4000) / sum(c(6000, 4000)),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5),
    nu = c(0.4, 0.6)
  )
  wide <- prec_twophase(frame, n_phase1 = 2000, phase1_cost = 1, alpha = 0.01)
  base <- prec_twophase(frame, n_phase1 = 2000, phase1_cost = 1)
  narrow <- prec_twophase(frame, n_phase1 = 2000, phase1_cost = 1, alpha = 0.10)

  expect_equal(wide$se, base$se, tolerance = 1e-12)
  expect_equal(narrow$se, base$se, tolerance = 1e-12)
  expect_gt(wide$moe, base$moe)
  expect_lt(narrow$moe, base$moe)
  expect_equal(wide$moe, qnorm(0.995) * wide$se, tolerance = 1e-12)
  expect_error(prec_twophase(
    frame,
    n_phase1 = 2000,
    phase1_cost = 1,
    alpha = 1.5
  ))
})

test_that("a two-phase plan keeps its alpha through prec_twophase", {
  plan <- n_twophase(.tp_frame(), phase1_cost = 1, budget = 50000)
  r <- prec_twophase(plan)

  expect_true(is.finite(r$moe))
  expect_equal(r$moe, qnorm(0.975) * r$se, tolerance = 1e-12)
  # The round trip rebuilds the same problem, so the margin must survive it.
  expect_equal(
    prec_twophase(n_twophase(r, budget = 50000))$moe,
    r$moe,
    tolerance = 1e-6
  )
})

## The whole-unit design meets the cv target it was planned for. Rounding
## phase 1 up and each phase-2 size down to its phase-1 pool used to leave
## these three frames just above their target.

test_that("the fielded two-phase design reaches its cv target", {
  frames <- list(
    list(
      N = c(1599, 2526, 1532),
      mean = c(87.0333, 34.564, 12.062),
      sd = c(113.038, 46.6399, 5.6358),
      unit_cost = c(4, 1, 10),
      phase1_cost = 1.4,
      cv = 0.0658363
    ),
    list(
      N = c(3696, 4846, 854, 741),
      mean = c(59.6229, 41.8391, 53.4869, 39.7841),
      sd = c(33.4793, 44.8289, 64.365, 16.3392),
      unit_cost = c(9, 6, 4, 1),
      phase1_cost = 1.9,
      cv = 0.0333584
    ),
    list(
      N = c(1429, 993, 859),
      mean = c(36.7885, 78.4711, 31.1814),
      sd = c(31.6594, 87.5611, 25.0377),
      unit_cost = c(2, 10, 8),
      phase1_cost = 1.3,
      cv = 0.0715941
    )
  )
  for (f in frames) {
    frame <- data.frame(
      stratum = seq_along(f$N),
      share = f$N / sum(f$N),
      mean = f$mean,
      sd = f$sd,
      unit_cost = f$unit_cost
    )
    fit <- n_twophase(frame, phase1_cost = f$phase1_cost, cv = f$cv)
    expect_lte(fit$cv, f$cv * (1 + 1e-12))
  }
})

test_that("print() errors on arguments it does not use", {
  fit <- n_twophase(frame4, phase1_cost = 1, budget = 50000)
  expect_error(print(fit, bogus_arg = 1), "bogus_arg")
})

## The whole-unit design is the best one in whole units

twophase_oracle <- function(fr, mu, cv = NULL, budget = NULL, c1 = 1) {
  spec <- svyplan:::.twophase_frame(fr, NULL, mu)
  W <- spec$W
  A <- spec$A
  term <- W^2 * spec$S^2
  var_pop <- A + sum(W * spec$S^2)
  cost <- fr$unit_cost
  cv_of <- function(n1, n) {
    svyplan:::.twophase_cv(n1, A + sum(term * n1 / n), mu, Inf, var_pop)
  }
  best <- Inf
  n1_max <- if (is.null(budget)) 2000 else floor((budget - sum(cost)) / c1)
  for (n1 in 2:n1_max) {
    cap <- floor(W * n1)
    if (any(cap < 1)) {
      next
    }
    if (!is.null(cv) && c1 * n1 + sum(cost) >= best) {
      break
    }
    for (na in seq_len(cap[1])) {
      if (!is.null(cv)) {
        ok <- vapply(
          seq_len(cap[2]),
          function(nb) {
            cv_of(n1, c(na, nb)) <= cv + 1e-12
          },
          logical(1)
        )
        if (any(ok)) {
          best <- min(best, c1 * n1 + sum(cost * c(na, which(ok)[1])))
        }
      } else {
        nb <- min(cap[2], floor((budget - c1 * n1 - cost[1] * na) / cost[2]))
        if (nb >= 1) best <- min(best, cv_of(n1, c(na, nb)))
      }
    }
  }
  best
}

test_that("the whole-unit design is the cheapest or most precise in whole units", {
  skip_on_cran()
  cases <- list(
    list(
      N = c(468, 310),
      sd = c(21, 6),
      mean = c(78, 75),
      cost = c(2, 3),
      cv = 0.099
    ),
    list(
      N = c(516, 467),
      sd = c(1, 12),
      mean = c(50, 35),
      cost = c(6, 7),
      cv = 0.071
    ),
    list(
      N = c(510, 599),
      sd = c(8, 20),
      mean = c(34, 24),
      cost = c(1, 14),
      cv = 0.061
    ),
    list(
      N = c(477, 300),
      sd = c(20, 28),
      mean = c(50, 65),
      cost = c(13, 13),
      budget = 435
    ),
    list(
      N = c(503, 280),
      sd = c(11, 16),
      mean = c(59, 78),
      cost = c(8, 2),
      budget = 406
    ),
    list(
      N = c(510, 599),
      sd = c(8, 20),
      mean = c(34, 24),
      cost = c(1, 14),
      budget = 539
    ),
    # The optimum lies below the bound's minimum, so the downward scan finds
    # it.
    list(
      N = c(486, 286),
      sd = c(14.6, 4.7),
      mean = c(25, 52),
      cost = c(14.9, 10),
      cv = 0.1193,
      c1 = 1.22
    ),
    list(
      N = c(267, 401),
      sd = c(13.8, 10.7),
      mean = c(58, 28),
      cost = c(8.7, 13.9),
      budget = 1392.6,
      c1 = 0.973
    )
  )
  for (x in cases) {
    fr <- data.frame(
      stratum = c("a", "b"),
      share = x$N / sum(x$N),
      sd = x$sd,
      mean = x$mean,
      unit_cost = x$cost
    )
    c1 <- x$c1 %||% 1
    if (!is.null(x$cv)) {
      fit <- n_twophase(fr, phase1_cost = c1, cv = x$cv, mean = 50)
      expect_lte(fit$cv, x$cv + 1e-12)
      expect_equal(
        fit$cost,
        twophase_oracle(fr, 50, cv = x$cv, c1 = c1),
        info = paste("cv", x$cv)
      )
    } else {
      fit <- n_twophase(fr, phase1_cost = c1, budget = x$budget, mean = 50)
      expect_lte(fit$cost, x$budget + 1e-9)
      expect_equal(
        fit$cv,
        twophase_oracle(fr, 50, budget = x$budget, c1 = c1),
        info = paste("budget", x$budget)
      )
    }
  }
})

## The work of the search is held as a count of exact solves, which does not
## depend on the load of the machine. A finite N or a fixed phase 1 narrows
## the range to a few solves, as the help page states.
test_that("a cheap screener searches a wide phase-1 range within the solve limit", {
  skip_on_cran()
  strong <- transform(frame4, mean = c(10, 200, 5, 400))
  fit <- n_twophase(strong, phase1_cost = 0.01, budget = 50000)
  expect_identical(fit$status, "optimal")
  expect_lte(fit$search$solves, 1000L)
  expect_lte(fit$cost, 50000 + 1e-6)

  finite <- n_twophase(strong, phase1_cost = 0.01, budget = 50000, N = 1e6)
  expect_identical(finite$status, "optimal")
  expect_lte(finite$search$solves, 10L)

  fixed <- n_twophase(
    strong,
    phase1_cost = 0.01,
    budget = 50000,
    n_phase1 = fit$n[[1]]
  )
  expect_identical(fixed$status, "optimal")
  expect_lte(fixed$search$solves, 10L)
  expect_equal(fixed$cv, fit$cv)
})

## The November 3 review: supplied pins, the census cap, the comparator basis,
## the printed fraction and the search record

.tp_brute <- function(
  frame,
  phase1_cost,
  N,
  budget = NULL,
  cv = NULL,
  resp_rate = 1
) {
  spec <- svyplan:::.twophase_frame(frame, NULL, NULL)
  term <- spec$d2 / spec$r2 * spec$W^2 * spec$S^2
  a_eff <- spec$A / resp_rate
  var_pop <- spec$A + sum(spec$d2 * spec$W * spec$S^2)
  best <- NULL
  for (n1 in seq_len(N)) {
    cap <- floor(resp_rate * spec$W * n1)
    # A stratum without variance takes exactly one unit: more add cost and
    # no precision, none leaves its mean unobserved.
    sizes <- lapply(seq_along(cap), function(h) {
      if (spec$pinned[h]) {
        cap[h]
      } else if (cap[h] < 1) {
        integer(0)
      } else if (term[h] == 0) {
        1L
      } else {
        seq_len(cap[h])
      }
    })
    if (any(lengths(sizes) == 0L)) {
      next
    }
    g <- as.matrix(expand.grid(sizes))
    cost <- as.vector(phase1_cost * n1 + g %*% spec$cost)
    inv <- sweep(1 / g, 2, term, `*`)
    inv[, term == 0] <- 0
    v <- a_eff / n1 + rowSums(inv)
    cvs <- sqrt(pmax(v - var_pop / N, 0)) / abs(spec$mu)
    ok <- if (is.null(budget)) cvs <= cv * (1 + 1e-9) else cost <= budget + 1e-9
    if (!any(ok)) {
      next
    }
    value <- if (is.null(budget)) cost else cvs
    i <- which(ok)[which.min(value[ok])]
    if (is.null(best) || value[i] < best$value - 1e-12) {
      best <- list(n1 = n1, n_int = unname(g[i, ]), value = value[i])
    }
  }
  best
}

test_that("a take_all stratum takes its whole pool in the whole design", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = c(1, 3),
    mean = c(10, 20),
    unit_cost = c(10, 1),
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(frame, phase1_cost = 1, N = 100, budget = 100)
  o <- fit
  expect_equal(o$detail$.n_issued[1], floor(0.5 * o$n[["n_phase1"]]))
  expect_lte(o$cost, 100)
  oracle <- .tp_brute(frame, 1, 100, budget = 100)
  expect_equal(o$n[["n_phase1"]], oracle$n1)
  expect_equal(o$detail$.n_issued, oracle$n_int)
  expect_equal(o$cv, oracle$value)

  fit <- n_twophase(frame, phase1_cost = 1, N = 100, cv = 0.1)
  o <- fit
  expect_equal(o$detail$.n_issued[1], floor(0.5 * o$n[["n_phase1"]]))
  expect_lte(o$cv, 0.1)
  oracle <- .tp_brute(frame, 1, 100, cv = 0.1)
  expect_equal(o$cost, oracle$value)
  expect_equal(o$detail$.n_issued, oracle$n_int)
})

test_that("pins are kept with unequal response and a zero-variance pinned stratum", {
  frames <- list(
    list(
      N = 120,
      frame = data.frame(
        stratum = c("A", "B", "C"),
        share = rep(1 / 3, 3),
        sd = c(1.6, 0.5, 0.3),
        mean = c(16, 41, 20),
        unit_cost = c(3, 3, 10),
        resp_rate = c(0.8, 0.6, 0.6),
        take_all = c(FALSE, TRUE, FALSE)
      )
    ),
    list(
      N = 80,
      frame = data.frame(
        stratum = c("A", "B"),
        share = c(0.5, 0.5),
        sd = c(0, 2),
        mean = c(30, 12),
        unit_cost = c(3, 1),
        resp_rate = c(0.6, 1),
        take_all = c(TRUE, FALSE)
      )
    )
  )
  for (item in frames) {
    frame <- item$frame
    N <- item$N
    for (args in list(list(budget = 120), list(cv = 0.08))) {
      fit <- do.call(n_twophase, c(list(frame, phase1_cost = 1, N = N), args))
      o <- fit
      expect_equal(
        o$detail$.n_issued[frame$take_all],
        floor(fit$detail$share[frame$take_all] * o$n[["n_phase1"]])
      )
      oracle <- do.call(.tp_brute, c(list(frame, 1, N), args))
      expect_equal(if (is.null(args$budget)) o$cost else o$cv, oracle$value)
    }
  }
})

test_that("a phase 1 capped at the census solves phase 2 again", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = c(1, 3),
    mean = c(0, 100),
    unit_cost = 10
  )
  for (budget in c(150, 300, 500, 800)) {
    free <- n_twophase(
      frame,
      phase1_cost = 1,
      N = 100,
      budget = budget,
      single_cost = 5.05
    )
    fixed <- n_twophase(
      frame,
      phase1_cost = 1,
      N = 100,
      budget = budget,
      single_cost = 5.05,
      n_phase1 = 100
    )
    expect_equal(free$continuous$n[["n_phase1"]], 100)
    expect_equal(free$continuous$cost, fixed$continuous$cost)
    expect_equal(free$continuous$cv, fixed$continuous$cv)
    expect_equal(free$continuous$detail$.nu, fixed$continuous$detail$.nu)
    expect_lte(free$continuous$cv, free$cv * (1 + 1e-9))
    expect_null(free$params$n_phase1_fixed)
  }
  fit <- n_twophase(
    frame,
    phase1_cost = 1,
    N = 100,
    budget = 500,
    single_cost = 5.05
  )
  expect_false(fit$single_phase$better)
  # cv mode used to stop with "not reachable" although the census reaches it
  fit <- n_twophase(frame, phase1_cost = 1, N = 100, cv = 0.03)
  expect_equal(fit$continuous$cost, 117.4, tolerance = 1e-3)
  expect_lte(fit$cv, 0.03)
  expect_error(
    n_twophase(
      transform(frame, mean = c(10, 10)),
      phase1_cost = 1,
      N = 100,
      cv = 1e-6,
      resp_rate = 0.5
    ),
    "phase-1 census"
  )
})

test_that("the comparator's verdict is on the whole designs", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(351, 87) / sum(c(351, 87)),
    sd = c(3.3, 2.1),
    mean = c(43, 29),
    unit_cost = c(2.1, 14.1)
  )
  fit <- n_twophase(
    frame,
    phase1_cost = 1.63,
    N = 438,
    cv = 0.0892,
    single_cost = 5.07
  )
  s <- fit$single_phase
  # continuous two-phase is cheaper, the whole single-phase design is
  expect_lt(fit$continuous$cost, s$continuous$cost)
  expect_lt(s$cost, fit$cost)
  expect_true(s$better)
  expect_equal(s$n, ceiling(s$continuous$n))
  expect_equal(s$cost, s$n * 5.07)
  expect_lte(s$cv, 0.0892)
  out <- capture.output(print(fit))
  expect_true(any(grepl(
    sprintf(
      "n = %d at cv %s, better here, skip phase 1",
      s$n,
      .fmt_versus(s$cv, 0.0892)
    ),
    out,
    fixed = TRUE
  )))
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl(sprintf("^  n +%d \\(continuous ", s$n), out)))

  budget <- n_twophase(
    frame,
    phase1_cost = 1.63,
    N = 438,
    budget = 500,
    single_cost = 5.07
  )
  s <- budget$single_phase
  expect_equal(s$n, floor(500 / 5.07))
  expect_identical(s$better, s$cv < budget$cv)
})

test_that("the printed fraction is the one of the integer solution", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = c(1, 3),
    mean = c(10, 20),
    unit_cost = c(10, 1),
    take_all = c(TRUE, FALSE)
  )
  for (r in c(1, 0.8)) {
    fit <- n_twophase(
      frame,
      phase1_cost = 1,
      N = 100,
      budget = 100,
      resp_rate = r
    )
    rows <- svyplan:::.twophase_strata_rows(fit)
    n1 <- fit$n[["n_phase1"]]
    take <- fit$detail$.n_issued
    expect_identical(rows$nu, .fmt_sig(take / (fit$detail$share * n1)))
    ## The pinned stratum takes its whole pool, at most resp_rate of it.
    expect_identical(take[1], floor(r * fit$detail$share[1] * n1))
    expect_lte(as.numeric(rows$nu[1]), r)
  }
})

test_that("a search a limit stopped is recorded and printed", {
  frame <- .tp_frame()
  fit <- n_twophase(frame, phase1_cost = 1, budget = 50000)
  expect_identical(fit$status, "optimal")
  expect_identical(fit$search$status, "optimal")
  expect_false(any(grepl("^search:", capture.output(print(fit)))))

  spec <- svyplan:::.twophase_frame(frame, NULL, NULL)
  term <- spec$W^2 * spec$S^2
  r <- svyplan:::.twophase_search(
    "budget",
    term,
    spec$cost,
    spec$W,
    1,
    1,
    spec$A,
    budget = 50000,
    incumbent = Inf,
    n1_range = c(1, 40000),
    max_solves = 1L
  )
  expect_identical(r$search$status, "limit")
  expect_identical(r$search$limit, "solves")
  expect_identical(r$search$solves, 1L)
  expect_gte(r$search$gap, 0)

  fit$search <- r$search
  fit$status <- "limit"
  expect_true(any(grepl(
    "^  search +stopped at the solves limit, gap",
    capture.output(print(fit))
  )))
  expect_true(any(grepl(
    "^  search +stopped at the solves limit",
    capture.output(print(summary(fit)))
  )))
})

test_that("a greedy start with an empty stratum does not stop the search", {
  # the greedy design left B at zero, its incumbent was Inf, and the search
  # compared against Inf - Inf
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(0.5, 0.5),
    sd = c(2.5, 0.2),
    mean = c(11.12535, 30.19312),
    unit_cost = c(1, 10),
    resp_rate = 0.6
  )
  fit <- n_twophase(frame, phase1_cost = 1, N = 80, budget = 89)
  o <- fit
  expect_true(all(o$detail$.n_issued >= 1))
  expect_lte(o$cost, 89)
  expect_true(is.finite(o$cv))
  expect_equal(o$cv, .tp_brute(frame, 1, 80, budget = 89)$value)
})

test_that("a pinned stratum keeps its pool while the cv repair grows phase 1", {
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(35, 43) / sum(c(35, 43)),
    sd = c(4.3, 3.6),
    mean = c(24, 18),
    unit_cost = c(12, 1),
    resp_rate = c(0.7, 1),
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(frame, phase1_cost = 0.3, N = 78, cv = 0.0746)
  o <- fit
  expect_equal(
    o$detail$.n_issued[1],
    floor(fit$detail$share[1] * o$n[["n_phase1"]])
  )
  expect_equal(o$cost, .tp_brute(frame, 0.3, 78, cv = 0.0746)$value)
})

## A stratum without variance takes one phase-2 unit

test_that("a frame with no variability returns its smallest design in both forms", {
  const <- data.frame(
    stratum = c("a", "b"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = 0,
    mean = 2,
    unit_cost = 3
  )
  checked <- character(0)
  for (args in list(list(cv = 0.05), list(budget = 100))) {
    expect_warning(
      fit <- do.call(n_twophase, c(list(const, phase1_cost = 1), args)),
      "no variability to plan for"
    )
    # Two phase-1 units populate both pools, one phase-2 unit observes each.
    expect_equal(unname(fit$continuous$n), c(2, 2))
    expect_equal(fit$continuous$cv, 0)
    expect_equal(fit$continuous$cost, 2 * 1 + 2 * 3)
    o <- fit
    expect_equal(unname(o$n), c(2, 2))
    expect_equal(o$detail$.n_issued, c(1, 1))
    expect_equal(o$cv, 0)
    expect_equal(o$cost, fit$continuous$cost)
    checked <- c(checked, names(args))
  }
  expect_setequal(checked, c("cv", "budget"))
  expect_error(
    suppressWarnings(n_twophase(const, phase1_cost = 1, budget = 5)),
    "does not cover the smallest design"
  )
})

test_that("strata without variance but different means take one unit each", {
  fr <- data.frame(
    stratum = c("a", "b"),
    share = c(50, 50) / sum(c(50, 50)),
    sd = 0,
    mean = c(2, 5),
    unit_cost = 1
  )
  for (args in list(list(cv = 0.05), list(budget = 100))) {
    # No stray warning from a bound evaluated over no strata.
    expect_no_warning(
      fit <- do.call(n_twophase, c(list(fr, phase1_cost = 1, N = 100), args))
    )
    expect_equal(fit$detail$.n_issued, c(1, 1))
    expect_equal(fit$continuous$n[["n_phase2"]], 2)
    oracle <- do.call(.tp_brute, c(list(fr, 1, 100), args))
    expect_equal(fit$detail$.n_issued, oracle$n_int)
    expect_equal(
      if (is.null(args$budget)) {
        fit$cost
      } else {
        fit$cv
      },
      oracle$value
    )
  }
})

test_that("a mixed frame matches the brute-force oracle with the floor", {
  # Oracle: exhaustive whole designs on a 40-unit frame, one unit forced in
  # the zero-variance stratum.
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    share = c(16, 12, 12) / sum(c(16, 12, 12)),
    sd = c(2, 0, 1.2),
    mean = c(10, 20, 14),
    unit_cost = c(3, 5, 1)
  )
  for (args in list(list(budget = 60), list(cv = 0.06))) {
    fit <- do.call(n_twophase, c(list(fr, phase1_cost = 1, N = 40), args))
    o <- fit
    oracle <- do.call(.tp_brute, c(list(fr, 1, 40), args))
    expect_equal(o$detail$.n_issued[2], 1)
    expect_equal(o$detail$.n_issued, oracle$n_int)
    expect_equal(if (is.null(args$budget)) o$cost else o$cv, oracle$value)
  }
})

test_that("the floor does not change the optimum of the other strata", {
  # Closed form: the floor is a fixed cost c_h, so at a fixed phase-1 size
  # the other fractions are the ones the frame without that stratum's cost
  # gives, and in cv mode the phase-1 size does not move at all.
  z <- transform(frame4, sd = c(12, 0, 8, 40))
  a <- n_twophase(z, phase1_cost = 1, cv = 0.02)
  b <- n_twophase(
    transform(z, unit_cost = c(2, 0, 1, 9)),
    phase1_cost = 1,
    cv = 0.02
  )
  expect_equal(a$continuous$n[["n_phase1"]], b$continuous$n[["n_phase1"]])
  expect_equal(a$continuous$detail$.nu[-2], b$continuous$detail$.nu[-2])
  expect_equal(a$continuous$cost - b$continuous$cost, 5)
  # With a fixed phase 1 and spare budget, nothing is spent on the stratum
  # beyond its one unit.
  f <- n_twophase(z, phase1_cost = 1, budget = 50000, n_phase1 = 8000)
  expect_equal(f$detail$.n_issued[2], 1)
  # Every other stratum is carried whole, and the floored one is not
  # reported as carried whole.
  expect_equal(f$detail$take_all, c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(f$continuous$detail$.nu[2] * 0.25 * 8000, 1)
})

test_that("a known level is a take_all stratum at no cost", {
  fr <- data.frame(
    stratum = c("screened_out", "eligible"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(0, 3),
    mean = c(0, 12),
    unit_cost = c(0, 4),
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(fr, phase1_cost = 1, cv = 0.05)
  # Carried whole at no cost, not one unit at a cost.
  expect_equal(fit$continuous$detail$.nu[1], 1)
  expect_equal(
    fit$detail$.n_issued[1],
    floor(0.6 * fit$n[["n_phase1"]])
  )
  expect_true(is.finite(fit$cv))
})

test_that("prec_twophase() reads a fit with a stratum without variance", {
  z <- transform(frame4, sd = c(12, 0, 8, 40))
  fit <- n_twophase(z, phase1_cost = 1, budget = 50000)
  pr <- prec_twophase(fit, solution = "continuous")
  expect_equal(pr$cv, fit$continuous$cv, tolerance = 1e-10)
  expect_equal(prec_twophase(fit)$cv, fit$cv, tolerance = 1e-10)
  expect_equal(pr$params$cost, fit$continuous$cost, tolerance = 1e-8)
})

test_that("a budget too small for every stratum keeps the floored unit", {
  # Two phase-1 units leave stratum b an empty pool, so the design is the
  # starting one and is reported unestimable, but stratum a still holds the
  # one unit its mean needs. Found by comparing random frames against the
  # code without the floor in the starting design.
  fr <- data.frame(
    stratum = c("a", "b"),
    share = c(39, 14) / sum(c(39, 14)),
    sd = c(0, 2.671),
    mean = c(13.6, 3.72),
    unit_cost = 0.5
  )
  expect_warning(
    fit <- n_twophase(fr, phase1_cost = 2, N = 53, budget = 5),
    "rounds to zero units in 'b'"
  )
  expect_equal(fit$n[["n_phase1"]], 2)
  expect_equal(fit$detail$.n_issued, c(1, 0))
  expect_true(is.infinite(fit$cv))
})

test_that("n_twophase() and prec_twophase() support var, p, and eligibility_rate", {
  fr_sd <- data.frame(
    stratum = c("A", "B"),
    share = c(6000, 4000) / sum(c(6000, 4000)),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  fr_var <- transform(fr_sd, var = sd^2, sd = NULL)
  fit_sd <- n_twophase(fr_sd, phase1_cost = 1, cv = 0.02)
  fit_var <- n_twophase(fr_var, phase1_cost = 1, cv = 0.02)
  expect_equal(fit_var$continuous$n, fit_sd$continuous$n)
  expect_equal(fit_var$continuous$detail$.nu, fit_sd$continuous$detail$.nu)
  expect_error(
    n_twophase(transform(fr_sd, var = sd^2), phase1_cost = 1, cv = 0.02),
    "not both"
  )

  # Proportion frame derives sd = sqrt(p * (1 - p)), between, and mu
  fr_p <- data.frame(
    stratum = c("A", "B"),
    share = c(6000, 4000) / sum(c(6000, 4000)),
    p = c(0.2, 0.5),
    unit_cost = c(2, 5)
  )
  fr_p_ref <- transform(fr_p, sd = sqrt(p * (1 - p)), mean = p, p = NULL)
  fit_p <- n_twophase(fr_p, phase1_cost = 1, cv = 0.05)
  fit_p_ref <- n_twophase(fr_p_ref, phase1_cost = 1, cv = 0.05)
  expect_equal(fit_p$continuous$n, fit_p_ref$continuous$n)
  expect_equal(fit_p$continuous$detail$.nu, fit_p_ref$continuous$detail$.nu)
  expect_equal(
    prec_twophase(fit_p, solution = "continuous")$cv,
    fit_p$continuous$cv
  )

  # eligibility_rate scales phase-1 yield, nu cap, and finite-population N
  fit_elig <- n_twophase(
    fr_sd,
    phase1_cost = 1,
    cv = 0.02,
    N = 10000,
    eligibility_rate = 0.8
  )
  expect_gt(
    fit_elig$continuous$n[["n_phase1"]],
    fit_sd$continuous$n[["n_phase1"]]
  )
  expect_true(all(fit_elig$continuous$detail$.nu <= 0.8 + 1e-9))
  pr_elig <- prec_twophase(fit_elig, solution = "continuous")
  expect_equal(pr_elig$cv, fit_elig$continuous$cv, tolerance = 1e-6)
  expect_equal(
    n_twophase(pr_elig)$continuous$n,
    fit_elig$continuous$n,
    tolerance = 1e-6
  )
  # Phase-1 census with resp_rate = 1 and nu = eligibility_rate has zero variance
  census_fr <- transform(fr_sd, nu = c(0.8, 0.8))
  expect_equal(
    prec_twophase(
      census_fr,
      n_phase1 = 10000,
      N = 10000,
      eligibility_rate = 0.8
    )$se,
    0,
    tolerance = 1e-7
  )
  # Profile carrying eligibility_rate works seamlessly
  pl <- svyplan(eligibility_rate = 0.8)
  expect_equal(
    n_twophase(
      fr_sd,
      phase1_cost = 1,
      cv = 0.02,
      N = 10000,
      plan = pl
    )$continuous$n,
    fit_elig$continuous$n
  )
})

## A stratum whose phase-2 unit costs nothing

test_that("a zero phase-2 cost keeps the stratum at the cap", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(500, 500) / sum(c(500, 500)),
    sd = c(10, 20),
    unit_cost = c(0, 5),
    mean = c(40, 60)
  )
  fixed <- n_twophase(f, phase1_cost = 1, budget = 5000, n_phase1 = 1000)
  expect_equal(fixed$continuous$detail$.nu[1], 1)
  expect_true(is.finite(fixed$continuous$cv))
  capped <- n_twophase(f, phase1_cost = 1, budget = 5000, N = 200)
  expect_equal(capped$continuous$n[["n_phase1"]], 200)
  expect_true(is.finite(capped$continuous$cv))
  free <- transform(f, unit_cost = c(0, 0))
  cv_fixed <- n_twophase(free, phase1_cost = 1, cv = 0.05, n_phase1 = 1000)
  expect_equal(cv_fixed$continuous$detail$.nu, c(1, 1))
  expect_equal(
    n_twophase(free, phase1_cost = 1, cv = 0.05)$continuous$cv,
    0.05,
    tolerance = 1e-6
  )
  rr <- n_twophase(
    f,
    phase1_cost = 1,
    budget = 5000,
    n_phase1 = 1000,
    resp_rate = 0.8,
    eligibility_rate = 0.5
  )
  expect_equal(rr$continuous$detail$.nu[1], 0.4)
  expect_equal(fixed$params$take_all, c(FALSE, FALSE))
  refit <- n_twophase(
    transform(f, unit_cost = c(5, 5)),
    phase1_cost = 1,
    budget = 5000,
    n_phase1 = 1000
  )
  expect_lt(refit$continuous$detail$.nu[1], 1)
})

test_that("a single-phase comparator at zero cost does not stop the fit", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(5000, 5000) / sum(c(5000, 5000)),
    sd = c(10, 20),
    unit_cost = c(10, 10),
    mean = c(40, 60)
  )
  for (z in list(
    n_twophase(f, phase1_cost = 1, cv = 0.05, single_cost = 0),
    n_twophase(f, phase1_cost = 1, budget = 5000, single_cost = 0)
  )) {
    expect_false(z$single_phase$reaches_target)
    expect_false(z$single_phase$better)
  }
})

## A degenerate two-phase design within its frame, and its round trip

test_that("a degenerate design never requires more phase-1 units than N", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(1, 99) / sum(c(1, 99)),
    sd = 0,
    mean = 50,
    unit_cost = 1
  )
  z <- suppressWarnings(n_twophase(f, phase1_cost = 1, budget = 5000, N = 50))
  expect_lte(z$continuous$n[["n_phase1"]], 50)
  expect_equal(z$cv, Inf)
  expect_error(
    suppressWarnings(n_twophase(f, phase1_cost = 1, cv = 0.05, N = 50)),
    "short of the target"
  )
  free <- suppressWarnings(n_twophase(f, phase1_cost = 1, budget = 5000))
  expect_equal(free$continuous$n[["n_phase1"]], 100)
})

test_that("a two-phase precision result takes overrides and errors on bad costs", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(5000, 5000) / sum(c(5000, 5000)),
    sd = c(10, 20),
    unit_cost = c(10, 10),
    mean = c(40, 60)
  )
  pr <- prec_twophase(n_twophase(f, phase1_cost = 1, budget = 5000))
  expect_equal(
    n_twophase(pr, phase1_cost = 2)$continuous$n,
    n_twophase(f, phase1_cost = 2, cv = pr$cv)$continuous$n
  )
  expect_equal(
    n_twophase(pr, N = 20000, resp_rate = 0.8)$continuous$n,
    n_twophase(
      f,
      phase1_cost = 1,
      cv = pr$cv,
      N = 20000,
      resp_rate = 0.8
    )$continuous$n
  )
  expect_error(n_twophase(pr, bogus = 1), "unused argument: 'bogus'")
  nu <- transform(f, nu = c(0.4, 0.6))
  expect_error(
    prec_twophase(nu, n_phase1 = 1000, phase1_cost = -5),
    "'phase1_cost' must be positive"
  )
  expect_error(
    prec_twophase(nu, n_phase1 = 1000, fixed_cost = -100),
    "'fixed_cost' must be a non-negative"
  )
})

test_that("the two-phase search gives one design at every scale", {
  mk <- function(s) {
    data.frame(
      stratum = c("A", "B"),
      share = c(5000, 5000) / sum(c(5000, 5000)),
      sd = c(1, 2) * s,
      mean = c(10, 20) * s,
      unit_cost = c(2, 5)
    )
  }
  ## In cv mode six designs tie at the least cost 312 by enumeration, so
  ## the test asks for that cost and for one design at every scale.
  picked <- list()
  for (s in c(1e-30, 1e-18, 1e-9, 1e9, 1e18)) {
    o <- n_twophase(mk(s), phase1_cost = 1, budget = 500)
    expect_equal(unname(o$n), c(316, 50))
    expect_equal(o$cv, 0.02368233, tolerance = 1e-6)
    o <- n_twophase(mk(s), phase1_cost = 1, cv = 0.03)
    expect_equal(o$cost, 312)
    expect_lte(o$cv, 0.03)
    picked[[length(picked) + 1L]] <- c(o$n[["n_phase1"]], o$detail$.n_issued)
  }
  expect_length(unique(picked), 1L)
})

test_that("assurance counts the planned respondents without rounding dust", {
  expect_equal(
    .assure_size(100 * 0.14, 0.14, 0.95),
    .assure_size(14, 0.14, 0.95)
  )
  expect_equal(.assure_size(14.2, 0.14, 0.95), .assure_size(15, 0.14, 0.95))
})

test_that("a two-phase design without a mean reports its cv as undefined", {
  ft <- data.frame(
    stratum = c("A", "B"),
    share = c(500, 500) / sum(c(500, 500)),
    sd = c(10, 20),
    unit_cost = c(2, 5)
  )
  tp <- n_twophase(ft, phase1_cost = 1, budget = 500)
  expect_identical(format(tp), "svyplan_twophase [n_phase1=112, n_phase2=110]")
  expect_true(any(grepl(
    "^  cv +needs a mean$",
    capture.output(print(tp))
  )))
  tm <- n_twophase(
    transform(ft, mean = c(40, 60)),
    phase1_cost = 1,
    budget = 500
  )
  expect_match(format(tm), "cv=0\\.0353\\]$")
})

test_that("an assured phase 1 beyond a finite frame is flagged and capped", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  expect_warning(
    fit <- n_twophase(
      fr,
      phase1_cost = 1,
      cv = 0.01,
      N = 1000,
      resp_rate = 0.8,
      assurance = 0.95
    ),
    "1005 units in phase 1, more than the population of 1000",
    class = "svyplan_warning_assurance_unattainable"
  )
  o <- fit
  expect_gt(o$assured_phase1, 1000)
  expect_false(o$assured_feasible)
  # The pool is the expected classified count of the whole frame at most.
  expect_identical(o$pool, floor(0.8 * c(0.6, 0.4) * 1000))
  expect_lte(sum(o$pool), 0.8 * 1000)
  expect_match(
    capture.output(print(fit)),
    "beyond the population of 1000",
    all = FALSE
  )
  inside <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.02,
    N = 1000,
    resp_rate = 0.8,
    assurance = 0.95
  )
  expect_true(inside$assured_feasible)
  expect_no_match(capture.output(print(inside)), "beyond the population")
})

test_that("the comparator breaks a precision tie on cost", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  # A budget that buys a census either way, so both designs reach cv 0.
  for (single_cost in c(1, 10)) {
    fit <- n_twophase(
      fr,
      phase1_cost = 1,
      budget = 1e5,
      N = 1000,
      single_cost = single_cost
    )
    s <- fit$single_phase
    expect_equal(c(fit$cv, s$cv), c(0, 0), tolerance = 1e-9)
    expect_identical(s$better, s$cost < fit$cost)
  }
  expect_false(
    n_twophase(
      fr,
      phase1_cost = 1,
      budget = 1e5,
      N = 1000,
      single_cost = 10
    )$single_phase$better
  )
})

test_that("the comparator fields at least one unit per stratum", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(600, 400) / sum(c(600, 400)),
    sd = 0,
    mean = 50,
    unit_cost = c(2, 5)
  )
  expect_warning(
    fit <- n_twophase(fr, phase1_cost = 1, cv = 0.05, between = 0),
    "no variability to plan for"
  )
  s <- fit$single_phase
  expect_identical(s$n, 2)
  expect_identical(s$cv, 0)
  out <- capture.output(print(fit))
  expect_match(out, "n = 2 at cv 0,", all = FALSE)
  expect_no_match(out, "Inf")
})

test_that("an assured issue beyond the stratum frame is not feasible", {
  f <- data.frame(
    stratum = c("a", "b"),
    share = c(100, 900) / sum(c(100, 900)),
    sd = c(5, 10),
    mean = c(10, 20),
    unit_cost = c(1, 3),
    resp_rate = c(0.6, 0.9)
  )
  plan <- function(n1) {
    n_twophase(
      f,
      phase1_cost = 2,
      budget = 4000,
      n_phase1 = n1,
      assurance = 0.99,
      N = 1000
    )
  }
  expect_warning(
    over <- plan(900),
    "exceeds what the stratum frame can classify in 'a'"
  )
  expect_identical(over$assured[1], 102)
  expect_false(over$assured_feasible)
  ## Phase 1 is fixed at 800, so the pool of 80 in 'a' cannot hold 99.
  expect_warning(short <- plan(800), "unless phase 1 is enlarged")
  expect_identical(short$assured[1], 99)
  expect_false(short$assured_feasible)
})
