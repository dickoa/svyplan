## Measure units at the edge of the double range

## A CV is free of the measure's unit, so every fit below must give the fit
## at unit 1. Oracle: the unit-1 fit, and refits for the slope.
unit_frame <- data.frame(
  stratum = c("a", "b", "c"),
  N = c(30, 40, 50),
  unit_cost = c(1, 1, 2)
)
unit_measures <- function(k, sd_z = c(1, 2, 4), k_obj = 1) {
  data.frame(
    stratum = rep(unit_frame$stratum, 3),
    name = rep(c("y", "z", "w"), each = 3),
    mean = c(rep(k, 6), rep(k_obj, 3)),
    sd = c(k * c(1, 2, 4), k * sd_z, k_obj * c(4, 2, 1))
  )
}
unit_ft_frame <- data.frame(
  stratum = c("U", "R"),
  N = c(1600, 2000),
  N_1 = c(40, 50),
  cost_1 = c(110, 190),
  cost_2 = c(14, 10)
)
unit_ft_measures <- function(k, k_obj = 1) {
  data.frame(
    stratum = rep(c("U", "R"), 4),
    name = rep(c("p1", "y1", "z", "u"), each = 2),
    p = c(0.35, 0.45, rep(NA, 6)),
    mean = c(NA, NA, c(100, 120) * k, c(100, 120, 90, 140) * k_obj),
    sd = c(NA, NA, c(25, 30) * k, c(25, 30, 35, 20) * k_obj),
    icc_1 = c(0.07, 0.04, 0.03, 0.08, 0.05, 0.05, 0.06, 0.03)
  )
}
expect_same_values <- function(x, ref) {
  expect_identical(is.na(x), is.na(ref))
  zero <- !is.na(ref) & ref == 0
  expect_identical(x[zero], ref[zero])
  keep <- !is.na(ref) & !zero
  expect_equal(x[keep] / ref[keep], rep(1, sum(keep)), tolerance = 1e-6)
}

test_that("slopes hold at a unit whose variance is subnormal", {
  budget_fit <- function(k, names, sd_z = c(1, 2, 4), cv = 0.26) {
    n_alloc_joint(
      unit_frame,
      unit_measures(k, sd_z),
      objective = "w",
      budget = 80,
      targets = data.frame(name = names, cv = cv)
    )
  }
  one <- budget_fit(1, "y")
  tiny <- budget_fit(1e-156, "y")
  expect_identical(tiny$optimization$slopes, "available")
  expect_same_values(
    tiny$continuous$constraints$.sensitivity,
    one$continuous$constraints$.sensitivity
  )
  expect_same_values(
    tiny$continuous$constraints$.objective_sensitivity,
    one$continuous$constraints$.objective_sensitivity
  )
  h <- 1e-5
  refit <- (budget_fit(1e-156, "y", cv = 0.26 + h)$continuous$objective_value -
    budget_fit(1e-156, "y", cv = 0.26 - h)$continuous$objective_value) /
    (2 * h)
  expect_equal(
    tiny$continuous$constraints$.objective_sensitivity / refit,
    1,
    tolerance = 1e-4
  )
  ## Two equal targets share one price, which no row owns, down to the
  ## smallest unit the range check admits.
  for (k in c(1e-156, 1e-157)) {
    pair <- budget_fit(k, c("y", "z"))
    expect_identical(pair$optimization$slopes, "available")
    expect_true(all(is.na(pair$continuous$constraints$.sensitivity)))
    expect_same_values(
      pair$optimization$budget_sensitivity,
      one$optimization$budget_sensitivity
    )
  }
  two <- budget_fit(1e-156, c("y", "z"), sd_z = c(3, 1, 2), cv = c(0.26, 0.3))
  ref <- budget_fit(1, c("y", "z"), sd_z = c(3, 1, 2), cv = c(0.26, 0.3))
  expect_same_values(
    two$continuous$constraints$.objective_sensitivity,
    ref$continuous$constraints$.objective_sensitivity
  )
  cheapest <- lapply(c(1, 1e-156), function(k) {
    n_alloc_joint(
      unit_frame,
      unit_measures(k),
      targets = data.frame(name = "y", cv = 0.26)
    )
  })
  expect_same_values(
    cheapest[[2]]$continuous$constraints$.sensitivity,
    cheapest[[1]]$continuous$constraints$.sensitivity
  )
})

test_that("the worst rule keeps its budget slope at a subnormal unit", {
  skip_on_cran()
  fits <- lapply(c(1, 1e-156), function(k) {
    n_alloc_joint(
      unit_frame,
      unit_measures(k, c(3, 1, 2)),
      objective = c("y", "z"),
      budget = 80,
      objective_rule = "worst"
    )
  })
  expect_identical(fits[[2]]$optimization$slopes, "available")
  expect_same_values(
    fits[[2]]$optimization$budget_sensitivity,
    fits[[1]]$optimization$budget_sensitivity
  )
})

test_that("an unrelated target's unit cannot give equivalent targets separate prices", {
  ## z and w have one relvariance, so they share a price at any unit of the
  ## unrelated y.
  measures <- unit_measures(1, sd_z = c(4, 2, 1), k_obj = 1.1)
  targets <- data.frame(name = c("y", "z", "w"), cv = c(0.26, 0.2, 0.2))
  fit <- function(k) {
    scaled <- transform(
      measures,
      mean = mean * rep(k, each = 3),
      sd = sd * rep(k, each = 3)
    )
    n_alloc_joint(unit_frame, scaled, targets = targets)
  }
  ref <- fit(rep(1, 3))
  mixed <- fit(c(1e-100, 1e140, 1e140))
  expect_true(all(
    ref$continuous$constraints$.binding,
    mixed$continuous$constraints$.binding
  ))
  expect_identical(
    is.na(ref$continuous$constraints$.sensitivity),
    c(FALSE, TRUE, TRUE)
  )
  expect_same_values(
    mixed$continuous$constraints$.sensitivity,
    ref$continuous$constraints$.sensitivity
  )
  expect_equal(
    mixed$continuous$detail$.n,
    ref$continuous$detail$.n,
    tolerance = 1e-6
  )
})

test_that("fixed-take worst caps use relative variances at extreme totals", {
  fit <- function(k, ratio) {
    measures <- unit_measures(k)[1:3, ]
    measures$mean <- measures$mean * ratio
    n_alloc_joint(
      unit_frame,
      measures,
      objective = "y",
      budget = 80,
      objective_rule = "worst"
    )
  }
  ## The squared total rounds to zero in the first case and to Inf in the
  ## second, while the variance and its relative value are representable.
  for (case in list(c(1e-156, 1e-8), c(1e145, 1e8))) {
    ref <- fit(1, case[2])
    scaled <- fit(case[1], case[2])
    expect_identical(scaled$optimization$slopes, "available")
    expect_same_values(
      scaled$continuous$objective_value,
      ref$continuous$objective_value
    )
    expect_same_values(
      scaled$optimization$budget_sensitivity,
      ref$optimization$budget_sensitivity
    )
    expect_equal(
      scaled$continuous$detail$.n,
      ref$continuous$detail$.n,
      tolerance = 1e-6
    )
    expect_identical(scaled$detail$.n, ref$detail$.n)
  }
})

test_that("equal worst caps still give a budget slope", {
  ## Oracle: a copy of y at any unit has y's relvariance, so the level and
  ## its price are y's alone.
  one <- n_alloc_joint(
    unit_frame,
    unit_measures(1),
    objective = "y",
    budget = 80,
    objective_rule = "worst"
  )
  for (k in c(1, 3.5)) {
    measures <- unit_measures(1)
    copy <- measures[1:3, ]
    copy$name <- "copy"
    copy$mean <- k * copy$mean
    copy$sd <- k * copy$sd
    pair <- n_alloc_joint(
      unit_frame,
      rbind(measures, copy),
      objective = c("y", "copy"),
      budget = 80,
      objective_rule = "worst"
    )
    expect_identical(pair$optimization$slopes, "available")
    expect_same_values(
      pair$optimization$budget_sensitivity,
      one$optimization$budget_sensitivity
    )
  }
})

test_that("an objective whose mean is negligible against its sd, or the reverse, is an error", {
  skip_on_cran()
  ## A relative variance is free of the unit, so these are refused at any
  ## unit. Inside the range a lone component scales by 1 / k^2 and its
  ## design does not move.
  refused <- "relative variances outside 1e-150 to 1e150"
  fit <- function(k, rule) {
    measures <- unit_measures(1)
    measures$mean[measures$name == "w"] <- k
    n_alloc_joint(
      unit_frame,
      measures,
      objective = "w",
      budget = 80,
      objective_rule = rule,
      targets = data.frame(name = "y", cv = 0.26)
    )
  }
  for (rule in c("sum", "worst")) {
    expect_error(fit(1e154, rule), paste0(refused, ".*w@.overall"))
    expect_error(fit(1e-80, rule), refused)
    ref <- fit(1, rule)
    for (k in c(1e70, 1e-70)) {
      inside <- fit(k, rule)
      expect_identical(inside$optimization$slopes, "available")
      expect_identical(inside$detail$.n, ref$detail$.n)
    }
  }
  ft <- function(k, rule) {
    measures <- unit_ft_measures(1)
    measures$mean[measures$name == "z"] <- k
    n_alloc_joint(
      unit_ft_frame,
      measures,
      targets = data.frame(name = "y1", cv = 0.08),
      objective = c("z", "u"),
      objective_rule = rule,
      budget = 8000,
      take_2_min = 6,
      take_2_max = 18
    )
  }
  for (rule in c("sum", "worst")) {
    expect_error(ft(1e154, rule), refused)
    expect_error(ft(1e-80, rule), refused)
  }
  ## A relative variance that underflows to zero, and one that overflows in
  ## a component of priority 0, are judged before division or weighting.
  edge <- function(frame, mean, sd_mult, priority, rule) {
    n <- nrow(frame)
    m <- data.frame(
      stratum = rep(frame$stratum, 2),
      name = rep(c("regular", "edge"), each = n),
      mean = rep(c(1, mean), each = n),
      sd = rep(seq_len(n), 2) * rep(c(1, sd_mult), each = n)
    )
    obj <- data.frame(name = c("regular", "edge"), priority = c(1, priority))
    if ("N_1" %in% names(frame)) {
      m$icc_1 <- 0.05
      n_alloc_joint(
        frame,
        m,
        objective = obj,
        objective_rule = rule,
        budget = 8000,
        take_2_min = 6,
        take_2_max = 18
      )
    } else {
      n_alloc_joint(
        frame,
        m,
        objective = obj,
        objective_rule = rule,
        budget = 80
      )
    }
  }
  for (frame in list(unit_frame, unit_ft_frame)) {
    for (rule in c("sum", "worst")) {
      expect_error(
        edge(frame, 1e155, 1e-15, 1, rule),
        paste0(refused, ".*edge@.overall")
      )
    }
    expect_error(
      edge(frame, 1e-155, 1e140, 0, "sum"),
      paste0(refused, ".*edge@.overall")
    )
  }
})

test_that("an objective measured in a unit near 1e-157 gives the unit-1 fit", {
  skip_on_cran()
  for (rule in c("sum", "worst")) {
    fits <- lapply(c(1, 1e-157), function(k) {
      n_alloc_joint(
        unit_frame,
        unit_measures(1, k_obj = k),
        objective = c("w", "z"),
        budget = 80,
        objective_rule = rule,
        targets = data.frame(name = "y", cv = 0.26)
      )
    })
    expect_same_values(
      fits[[2]]$continuous$objective_value,
      fits[[1]]$continuous$objective_value
    )
    expect_same_values(
      fits[[2]]$continuous$constraints$.objective_sensitivity,
      fits[[1]]$continuous$constraints$.objective_sensitivity
    )
    expect_same_values(
      fits[[2]]$optimization$budget_sensitivity,
      fits[[1]]$optimization$budget_sensitivity
    )
    expect_identical(fits[[2]]$detail$.n, fits[[1]]$detail$.n)
  }
})

test_that("free-take designs do not depend on the measure's unit", {
  skip_on_cran()
  cheapest <- function(k) {
    .quiet_lonely_psu(n_alloc_joint(
      unit_ft_frame,
      unit_ft_measures(k),
      targets = data.frame(name = "y1", cv = 0.08),
      take_2_min = 6,
      take_2_max = 18
    ))
  }
  one <- cheapest(1)
  for (k in c(1e-19, 1e-100, 1e-158)) {
    fit <- cheapest(k)
    expect_identical(fit$cost, one$cost)
    expect_identical(fit$optimization$slopes, "available")
    expect_same_values(
      fit$continuous$constraints$.sensitivity,
      one$continuous$constraints$.sensitivity
    )
  }
  ## Means a thousandth of the sd scale put the totals' squares below the
  ## double range while the variances stay in it.
  high_cv <- function(k) {
    m <- unit_ft_measures(1, k_obj = k)
    m$mean[m$name %in% c("z", "u")] <- m$mean[m$name %in% c("z", "u")] / 1e3
    m
  }
  for (rule in c("sum", "worst")) {
    fits <- lapply(c(1, 1e-157), function(k) {
      n_alloc_joint(
        unit_ft_frame,
        high_cv(k),
        targets = data.frame(name = "y1", cv = 0.08),
        objective = c("z", "u"),
        objective_rule = rule,
        budget = 8000,
        take_2_min = 6,
        take_2_max = 18
      )
    })
    expect_same_values(
      fits[[2]]$continuous$objective_value,
      fits[[1]]$continuous$objective_value
    )
    expect_same_values(
      fits[[2]]$optimization$budget_sensitivity,
      fits[[1]]$optimization$budget_sensitivity
    )
  }
})

test_that("a unit whose variances are outside the double range is an error", {
  refused <- "variances outside the range of double precision.*another unit"
  expect_error(
    n_alloc_joint(
      unit_frame,
      unit_measures(1e-160),
      targets = data.frame(name = "y", cv = 0.26)
    ),
    paste("precision constraints have", refused)
  )
  expect_error(
    n_alloc_joint(
      unit_frame,
      unit_measures(1, k_obj = 1e-160),
      objective = "w",
      budget = 80
    ),
    paste("objective components have", refused)
  )
  expect_error(
    n_alloc_joint(
      unit_frame,
      unit_measures(1e156),
      targets = data.frame(name = "y", cv = 0.26)
    ),
    refused
  )
  expect_error(
    n_alloc_joint(
      unit_ft_frame,
      unit_ft_measures(1e150),
      targets = data.frame(name = "y1", cv = 0.08),
      take_2_min = 6,
      take_2_max = 18
    ),
    refused
  )
  expect_error(
    n_alloc_joint(
      unit_ft_frame,
      unit_ft_measures(1, k_obj = 1e150),
      targets = data.frame(name = "y1", cv = 0.08),
      objective = "z",
      budget = 8000,
      take_2_min = 6,
      take_2_max = 18
    ),
    refused
  )
  ## The unit variance sd^2 is judged, not only the coefficients. Here it is
  ## near 1e-314 while large strata keep the coefficients in range.
  large <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(3e4, 4e4, 5e4),
    unit_cost = c(1, 1, 2)
  )
  expect_error(
    n_alloc_joint(
      large,
      unit_measures(3e-158)[1:3, ],
      targets = data.frame(name = "y", cv = 0.3)
    ),
    refused
  )
  expect_error(
    n_alloc_joint(
      unit_ft_frame,
      unit_ft_measures(1e-161),
      targets = data.frame(name = "y1", cv = 0.08),
      take_2_min = 6,
      take_2_max = 18
    ),
    refused
  )
  ## A mean near 1e155 with a small sd keeps the variances in range while the
  ## ceiling (cv * total)^2 overflows.
  big_mean <- unit_measures(1)
  big_mean$mean[1:3] <- 1e155
  big_mean$sd[1:3] <- 1e140
  expect_error(
    n_alloc_joint(
      unit_frame,
      big_mean,
      targets = data.frame(name = "y", cv = 0.26)
    ),
    paste("precision constraints have", refused)
  )
  ft_big <- unit_ft_measures(1)
  ft_big$mean[3:4] <- 1e153
  ft_big$sd[3:4] <- 1e140
  expect_error(
    n_alloc_joint(
      unit_ft_frame,
      ft_big,
      targets = data.frame(name = "y1", cv = 0.08),
      take_2_min = 6,
      take_2_max = 18
    ),
    paste("precision constraints have", refused)
  )
  ## A stratum far below the others is part of a column in range.
  measures <- unit_measures(1)
  measures$sd[1] <- 1e-200
  expect_no_error(n_alloc_joint(
    unit_frame,
    measures,
    targets = data.frame(name = "y", cv = 0.26)
  ))
})

test_that("the null space and the parallel check stay finite at any unit", {
  ## Oracle: the second column is twice the first, so (2, -1) up to a
  ## positive factor spans the null space.
  for (k in c(1, 1e-310, 1e300)) {
    null <- svyplan:::.gradient_null_space(k * cbind(c(1, 2, 3), c(2, 4, 6)))
    expect_true(all(is.finite(null$vectors)))
    z <- drop(null$vectors) / (null$scale / min(null$scale))
    expect_equal(z[1] / -z[2], 2)
  }
  ## Oracle: 1e-300 / 1e-160 / 1e-160 = 1e20, where the square of the
  ## total vanishes.
  expect_equal(svyplan:::.relative_to(1e-300, 1e-160), 1e20)
  expect_equal(
    svyplan:::.relative_to(matrix(1e-300, 2, 2), c(1e-160, 1)),
    matrix(c(1e20, 1e20, 1e-300, 1e-300), 2)
  )
  parallel <- svyplan:::.bethel_parallel_scale
  expect_equal(parallel(cbind(c(1, 2, 0)), 1e-300 * c(1, 2, 0)), 1e300)
  expect_identical(parallel(cbind(c(1, 2, 0)), 1e-310 * c(1, 2, 0)), NA_real_)
})

test_that("the support and weighted price of a dependence survive mixed scales", {
  ## Oracle: column 3 is twice column 1, so the null vector is (2, 0, -1, 0)
  ## in the unscaled columns, plus the zero column. Rates (1, 0, 2, 0) give
  ## 2 - 2 = 0, and (1, 0, 1, 0) and a priced zero column do not.
  G <- cbind(c(1, 2, 1), c(0, 1, 3), c(2, 4, 2), c(0, 0, 0))
  for (k in list(c(1e156, 1e-170, 1e-170, 1), c(1e-170, 1e156, 1e156, 1))) {
    scaled <- sweep(G, 2L, k, "*")
    expect_identical(
      svyplan:::.ambiguous_columns(scaled),
      c(TRUE, FALSE, TRUE, TRUE)
    )
    expect_false(svyplan:::.price_undetermined(scaled, k * c(1, 0, 2, 0)))
    expect_true(svyplan:::.price_undetermined(scaled, k * c(1, 0, 1, 0)))
    expect_true(svyplan:::.price_undetermined(scaled, k * c(1, 0, 2, 1)))
  }
})

test_that("free-take budget proofs and bounds use the scaled dual price", {
  skip_on_cran()
  ## A budget of 450 is below the certified minimum cost of about 460.
  for (rule in c("sum", "worst")) {
    for (k in c(1, 1e-158)) {
      expect_error(
        n_alloc_joint(
          unit_ft_frame,
          unit_ft_measures(k),
          targets = data.frame(name = "y1", cv = 0.08),
          objective = "z",
          objective_rule = rule,
          budget = 450,
          take_2_min = 6,
          take_2_max = 18,
          fpc = "unit"
        ),
        "'budget' cannot fund the precision targets"
      )
    }
  }
  ## A binding target in a unit of 1e-158 keeps the objective's lower bound
  ## of the unit-1 fit.
  skewed <- function(k) {
    m <- unit_ft_measures(k)
    m$sd[m$name == "y1"] <- c(60, 5) * k
    m
  }
  for (rule in c("sum", "worst")) {
    fits <- lapply(c(1, 1e-158), function(k) {
      n_alloc_joint(
        unit_ft_frame,
        skewed(k),
        targets = data.frame(name = "y1", cv = 0.03),
        objective = c("z", "u"),
        objective_rule = rule,
        budget = 3053,
        take_2_min = 6,
        take_2_max = 18,
        fpc = "unit"
      )
    })
    expect_true(fits[[1]]$continuous$constraints$.binding)
    expect_true(is.finite(fits[[1]]$optimization$objective_lower_bound))
    expect_same_values(
      fits[[2]]$optimization$objective_lower_bound,
      fits[[1]]$optimization$objective_lower_bound
    )
  }
})

test_that("the price check holds when priced columns are subnormal", {
  ## Oracle: column 2 is twice column 1, so the null vector is (2, -1) in
  ## the unscaled columns. Rates (1, 2) give 2 - 2 = 0 and (1, 0.5) do not.
  G <- 1e-310 * cbind(c(1, 2, 1), c(2, 4, 2))
  expect_false(svyplan:::.price_undetermined(G, c(1, 2)))
  expect_true(svyplan:::.price_undetermined(G, c(1, 0.5)))
})

test_that("a free-take lower bound meets the closed-form optimum", {
  ## One stratum with ICC and FPC zero: the cheapest cost per element is 2
  ## at take 10, so the optimum relvariance is (sd / mean)^2 / (budget / 2).
  frame <- data.frame(stratum = "a", N = 300, N_1 = 30, cost_1 = 10, cost_2 = 1)
  for (mean in c(1, 1e70)) {
    measures <- data.frame(
      stratum = "a",
      name = "y",
      mean = mean,
      sd = 1,
      icc_1 = 0
    )
    for (rule in c("sum", "worst")) {
      for (budget in c(48.7, 63.9)) {
        best <- (1 / mean / mean) / (budget / 2)
        fit <- n_alloc_joint(
          frame,
          measures,
          objective = "y",
          budget = budget,
          objective_rule = rule,
          take_2_min = 3,
          take_2_max = 10,
          fpc = "none"
        )
        lower <- fit$optimization$objective_lower_bound
        expect_identical(fit$optimization$classification, "optimal")
        expect_equal(lower / best, 1, tolerance = 1e-9)
        expect_lte(lower, fit$continuous$objective_value)
        expect_identical(fit$optimization$slopes, "available")
        expect_equal(
          fit$optimization$budget_sensitivity / (-best / budget),
          1,
          tolerance = 1e-9
        )
        if (rule == "worst") {
          expect_equal(unname(fit$optimization$objective_weights), 1)
        }
      }
    }
  }
})
