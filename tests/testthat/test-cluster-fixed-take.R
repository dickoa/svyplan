## Fixed takes under a precision target, sized without stage costs

## With every take after the first fixed, the cheapest design for a precision
## target is the one with the fewest PSUs for any costs. n_cluster()
## required stage_cost all the same. The oracle is the two-stage closed form
## CV^2 = V (1 + (m - 1) rho) / (n_1 m), with V the unit relvariance, m the
## take and rho the ICC, at full response and without fpc.

.fixed_take_n1 <- function(V, rho, m, cv) V * (1 + (m - 1) * rho) / (cv^2 * m)
.fixed_take_cv <- function(V, rho, m, n1) {
  sqrt(V * (1 + (m - 1) * rho) / (n1 * m))
}

test_that("the PSU count matches the closed form without costs", {
  cases <- expand.grid(
    V = c(4, 7 / 3),
    rho = c(0.02, 0.04),
    m = c(10, 25),
    cv = c(0.08, 0.1)
  )
  for (i in seq_len(nrow(cases))) {
    k <- cases[i, ]
    fit <- n_cluster(
      stage_n = c(NA, k$m),
      icc = k$rho,
      unit_relvar = k$V,
      cv = k$cv
    )
    lab <- paste(unlist(k), collapse = "/")
    n1 <- .fixed_take_n1(k$V, k$rho, k$m, k$cv)
    expect_equal(fit$n[[1L]], n1, tolerance = 1e-10, label = lab)
    whole <- fit$integer$n[[1L]]
    expect_identical(fit$integer$n[[2L]], as.integer(k$m), label = lab)
    expect_lte(.fixed_take_cv(k$V, k$rho, k$m, whole), k$cv * (1 + 1e-12))
    expect_gt(.fixed_take_cv(k$V, k$rho, k$m, whole - 1L), k$cv)
  }
})

test_that("the sizes equal those of the same call with any stage costs", {
  base <- list(
    stage_n = c(NA, 25),
    icc = 0.0402,
    cv = 0.10,
    unit_relvar = 4,
    eligible_per_unit = 1.25,
    resp_rate = c(0.95, 1)
  )
  free <- do.call(n_cluster, base)
  for (cost in list(c(40, 1), c(1, 1), c(1000, 3))) {
    costed <- do.call(n_cluster, c(base, list(stage_cost = cost)))
    expect_equal(free$n, costed$n, tolerance = 1e-12)
    expect_identical(free$integer$n, costed$integer$n)
    expect_equal(free$integer$cv, costed$integer$cv, tolerance = 1e-12)
  }
  three <- list(stage_n = c(NA, 3, 10), icc = c(0.03, 0.05), cv = 0.1)
  three$unit_relvar <- 4
  expect_identical(
    do.call(n_cluster, three)$integer$n,
    do.call(n_cluster, c(three, list(stage_cost = c(300, 50, 10))))$integer$n
  )
})

test_that("a design sized without costs reports no cost", {
  fit <- n_cluster(stage_n = c(NA, 25), icc = 0.04, cv = 0.1, unit_relvar = 4)
  expect_null(fit$params$stage_cost)
  expect_true(is.na(fit$cost))
  expect_true(is.na(fit$integer$cost))
  out <- capture.output(print(fit))
  expect_false(any(grepl("^  cost ", out)))
  expect_match(out[1L], "^Cluster allocation")
  s <- summary(fit)
  expect_null(s$cost)
  expect_false("cost" %in% s$design$row)
  expect_match(s$question, "^the fewest PSUs that give cv = 0.1")
  out <- capture.output(print(s))
  expect_false(any(grepl("Cost by stage", out)))
  pred <- predict(fit, data.frame(take_2 = c(20, 30)))
  expect_false(".cost" %in% names(pred))
  for (m in c(20, 30)) {
    whole <- ceiling(.fixed_take_n1(4, 0.04, m, 0.1))
    expect_identical(pred$.stage_1[pred$take_2 == m], whole)
  }
})

test_that("stage names come from the names of stage_n", {
  fit <- n_cluster(
    stage_n = c(area = NA, address = 26),
    icc = 0.04,
    cv = 0.1,
    unit_relvar = 4
  )
  expect_named(fit$integer$n, c("area", "address"))
  placed <- n_cluster(
    stage_n = c(take_2 = 26, n_1 = NA),
    icc = 0.04,
    cv = 0.1,
    unit_relvar = 4
  )
  expect_named(placed$integer$n, c("stage_1", "stage_2"))
  expect_identical(unname(placed$integer$n), unname(fit$integer$n))
})

test_that("an indicator table is sized without costs, overall and by domain", {
  one <- data.frame(name = "a", p = 0.3, cv = 0.1, icc_1 = 0.04)
  fit <- n_cluster(one, stage_n = c(NA, 25))
  expect_equal(
    fit$n[[1L]],
    .fixed_take_n1(0.7 / 0.3, 0.04, 25, 0.1),
    tolerance = 1e-10
  )
  expect_true(is.na(fit$integer$cost))

  ind <- data.frame(
    region = rep(c("South", "North"), each = 2),
    name = rep(c("a", "b"), 2),
    p = c(0.4, 0.2, 0.3, 0.1),
    cv = c(0.1, 0.15, 0.1, 0.15),
    icc_1 = c(0.03, 0.04, 0.02, 0.05)
  )
  free <- n_cluster(ind, domains = "region", stage_n = c(psu = NA, hh = 20))
  costed <- n_cluster(
    ind,
    stage_cost = c(psu = 50, hh = 10),
    domains = "region",
    stage_n = c(NA, 20)
  )
  keep <- c("region", "psu", "hh", ".total_n", ".cv", ".binding")
  expect_identical(free$integer$domains, costed$integer$domains[keep])
  expect_false(".cost" %in% names(free$domains))
  expect_false(any(grepl("cost", capture.output(print(free)))))
  expect_false(any(grepl("cost", capture.output(print(summary(free))))))
  pred <- predict(free, data.frame(target_mult = c(1, 0.9)))
  expect_false(".cost" %in% names(pred))
})

test_that("the plan route gives the same design without costs", {
  direct <- n_cluster(
    stage_n = c(NA, 25),
    icc = 0.04,
    unit_relvar = 4,
    cv = 0.1
  )
  via_plan <- n_cluster(
    plan = svyplan(icc = 0.04, stage_n = c(NA, 25), unit_relvar = 4),
    cv = 0.1
  )
  expect_identical(via_plan$integer$n, direct$integer$n)
  ind <- data.frame(name = "a", p = 0.3, cv = 0.1, icc_1 = 0.04)
  expect_identical(
    n_cluster(ind, plan = svyplan(stage_n = c(NA, 25)))$integer$n,
    n_cluster(ind, stage_n = c(NA, 25))$integer$n
  )
})

test_that("costs are required where they change the design", {
  required <- "'stage_cost' is required"
  expect_error(
    n_cluster(stage_n = c(NA, 25), icc = 0.04, unit_relvar = 4, budget = 1000),
    required
  )
  expect_error(n_cluster(icc = 0.04, unit_relvar = 4, cv = 0.1), required)
  expect_error(
    n_cluster(stage_n = c(30, NA), icc = 0.04, unit_relvar = 4, cv = 0.1),
    required
  )
  expect_error(
    n_cluster(
      stage_n = c(NA, NA, 10),
      icc = c(0.03, 0.05),
      unit_relvar = 4,
      cv = 0.1
    ),
    required
  )
  expect_error(
    n_cluster(data.frame(name = "a", p = 0.3, cv = 0.1, icc_1 = 0.04)),
    required
  )
  expect_error(
    n_cluster(
      stage_n = c(NA, 25),
      icc = 0.04,
      unit_relvar = 4,
      cv = 0.1,
      fixed_cost = 10
    ),
    "'fixed_cost' requires 'stage_cost'"
  )
  fit <- n_cluster(stage_n = c(NA, 25), icc = 0.04, unit_relvar = 4, cv = 0.1)
  for (col in c("budget", "cost_1", "fixed_cost")) {
    nd <- stats::setNames(data.frame(10), col)
    expect_error(predict(fit, nd), "sized without costs", label = col)
  }
  ind <- data.frame(name = "a", p = 0.3, cv = 0.1, icc_1 = 0.04)
  multi <- n_cluster(ind, stage_n = c(NA, 25))
  expect_error(
    predict(multi, data.frame(cost_mult = 2)),
    "sized without costs"
  )
})

## A 'deff' column at fixed takes
##
## A design effect measured at the fixed takes sizes the issued units as
## n_multi() does, and the PSU count is the smallest whole count whose units
## cover that size. n_multi() is the reference, a single-stage route.

.deff_table <- function() {
  data.frame(
    region = rep(c("C", "A", "B"), each = 2),
    name = rep(c("x", "y"), 3),
    p = c(0.15, 0.25, 0.3, 0.2, 0.4, 0.1),
    cv = c(0.1, 0.1, 0.1, 0.12, 0.1, 0.15),
    deff = c(1.4, 1.4, 1.8, 1.8, 2.2, 2.2)
  )
}

.deff_reference <- function(ind, take, ...) {
  ref <- n_multi(ind, domains = "region", ...)
  list(
    cont = ref$domains$.n,
    psu = ceiling(ref$integer$domains$.n / take),
    region = ref$domains$region
  )
}

test_that("PSU counts equal the n_multi() size divided by the take", {
  ind <- .deff_table()
  ## Floors below every size, at an exact multiple, one unit above one, and
  ## above every size.
  for (mn in list(NULL, 300, 800, 801, 2000)) {
    ref <- .deff_reference(ind, 20, min_n_domain = mn)
    fit <- n_cluster(
      ind[c(4, 1, 6, 2, 5, 3), ],
      domains = "region",
      stage_n = c(ea = NA, hh = 20),
      min_n_domain = mn
    )
    lab <- paste("min_n_domain", mn %||% "none")
    at <- match(ref$region, fit$domains$region)
    expect_equal(fit$domains$.total_n[at], ref$cont, label = lab)
    whole <- fit$integer$domains
    at <- match(ref$region, whole$region)
    expect_identical(as.numeric(whole$ea[at]), ref$psu, label = lab)
    expect_true(all(whole$hh == 20), label = lab)
    expect_equal(fit$integer$total_n, sum(ref$psu) * 20, label = lab)
  }
})

test_that("one PSU fewer misses a target or the minimum", {
  ind <- .deff_table()
  fit <- n_cluster(
    ind,
    domains = "region",
    stage_n = c(ea = NA, hh = 20),
    min_n_domain = 801
  )
  whole <- fit$integer$domains
  for (d in seq_len(nrow(whole))) {
    rows <- ind$region == whole$region[d]
    fewer <- (whole$ea[d] - 1) * 20
    at <- prec_multi(
      transform(ind[rows, ], cv = NULL, n = fewer),
      domains = "region"
    )$detail
    expect_true(
      fewer < 801 || any(at$.cv > ind$cv[rows]),
      label = whole$region[d]
    )
  }
})

test_that("precision at the whole sizes equals prec_multi() at those units", {
  ind <- transform(.deff_table(), eligible_per_unit = 0.8, resp_rate = 0.9)
  fit <- n_cluster(
    ind,
    domains = "region",
    stage_n = c(NA, 26),
    min_n_domain = 1000
  )
  whole <- fit$integer$domains
  units <- whole$.total_n[match(ind$region, whole$region)]
  ref <- prec_multi(transform(ind, cv = NULL, n = units), domains = "region")
  got <- prec_cluster(fit)$detail
  key <- paste(ind$region, ind$name)
  at <- match(key, paste(got$region, got$name))
  expect_equal(got$.cv[at], ref$detail$.cv, tolerance = 1e-12)
  expect_equal(got$.se[at], ref$detail$.se, tolerance = 1e-12)
  det <- fit$integer$detail
  expect_equal(
    det$.cv[match(key, paste(det$region, det$name))],
    ref$detail$.cv,
    tolerance = 1e-12
  )
})

test_that("margins, response and three stages agree with n_multi()", {
  base <- .deff_table()
  base$cv <- NULL
  cases <- list(
    list(ind = transform(base, moe = 0.04), take = c(NA, 20)),
    list(ind = transform(base, rmoe = 0.2, alpha = 0.1), take = c(NA, 20)),
    list(
      ind = transform(base, moe = 0.04, prop_method = "wilson"),
      take = c(NA, 20)
    ),
    list(
      ind = transform(base, cv = 0.1, eligible_per_unit = 1.7),
      take = c(NA, 20)
    ),
    list(ind = transform(base, cv = 0.1, deff = 0.8), take = c(NA, 20)),
    list(ind = transform(base, cv = 0.1), take = c(NA, 3, 10))
  )
  for (k in cases) {
    lab <- paste(names(k$ind), collapse = ",")
    ref <- .deff_reference(k$ind, prod(k$take[-1L]), min_n_domain = 700)
    fit <- n_cluster(
      k$ind,
      domains = "region",
      stage_n = k$take,
      min_n_domain = 700
    )
    at <- match(ref$region, fit$domains$region)
    expect_equal(fit$domains$.total_n[at], ref$cont, label = lab)
    whole <- fit$integer$domains
    expect_identical(
      as.numeric(whole$stage_1[match(ref$region, whole$region)]),
      ref$psu,
      label = lab
    )
  }
  mean_rows <- data.frame(
    region = c("A", "B"),
    name = "income",
    var = c(4e6, 9e6),
    mean = c(5000, 6000),
    cv = 0.05,
    deff = 2
  )
  ref <- .deff_reference(mean_rows, 15)
  fit <- n_cluster(mean_rows, domains = "region", stage_n = c(NA, 15))
  expect_identical(as.numeric(fit$integer$domains$stage_1), ref$psu)
  for (rate in c("resp_rate", "eligibility_rate")) {
    args <- stats::setNames(list(0.8), rate)
    ref <- do.call(.deff_reference, c(list(.deff_table(), 20), args))
    fit <- do.call(
      n_cluster,
      c(list(.deff_table(), domains = "region", stage_n = c(NA, 20)), args)
    )
    at <- match(ref$region, fit$integer$domains$region)
    expect_identical(
      as.numeric(fit$integer$domains$stage_1[at]),
      ref$psu,
      label = rate
    )
  }
})

test_that("a single table without domains follows the closed form", {
  ind <- data.frame(name = c("x", "y"), p = c(0.3, 0.2), cv = 0.1, deff = 1.9)
  fit <- n_cluster(ind, stage_n = c(ea = NA, hh = 25))
  n1 <- 4 * 1.9 / (0.1^2 * 25)
  expect_equal(fit$n[["ea"]], n1, tolerance = 1e-10)
  expect_identical(fit$integer$n[["ea"]], as.integer(ceiling(n1 - 1e-9)))
  expect_identical(fit$binding, "y")
  expect_true(is.na(fit$cost))
})

test_that("the result keeps the deff column and marks a floored domain", {
  ind <- .deff_table()
  fit <- n_cluster(
    ind,
    domains = "region",
    stage_n = c(ea = NA, hh = 20),
    min_n_domain = 800
  )
  expect_false(any(grepl("^(icc|var_ratio)_", names(fit$indicators))))
  expect_equal(fit$indicators$deff, ind$deff)
  expect_equal(fit$indicators$unit_relvar, (1 - ind$p) / ind$p)
  expect_identical(fit$binding_cause, "min_n_domain")
  held <- fit$domains$.total_n <= 800 * (1 + 1e-9)
  expect_true(any(held) && !all(held))
  expect_true(all(fit$domains$.binding[held] == "(min_n_domain)"))
  expect_true(all(fit$integer$domains$.binding[held] == "(min_n_domain)"))
  expect_false(any(fit$detail$.binding[
    fit$detail$region %in%
      fit$domains$region[held]
  ]))
  out <- paste(capture.output(print(fit)), collapse = "\n")
  expect_match(out, "(min_n_domain)", fixed = TRUE)
  expect_no_match(out, "icc")
  inputs <- summary(fit)$indicators
  expect_true("deff" %in% names(inputs))
  expect_false(any(grepl("^icc_", names(inputs))))
})

test_that("stage costs change no size and give the cost", {
  ind <- .deff_table()
  free <- n_cluster(ind, domains = "region", stage_n = c(ea = NA, hh = 20))
  costed <- n_cluster(
    ind,
    stage_cost = c(ea = 400, hh = 30),
    domains = "region",
    stage_n = c(NA, 20)
  )
  expect_identical(costed$integer$domains$ea, free$integer$domains$ea)
  expect_equal(
    costed$integer$cost,
    sum(costed$integer$domains$ea * (400 + 20 * 30))
  )
})

test_that("predict() refits from the deff column", {
  ind <- .deff_table()
  fit <- n_cluster(ind, domains = "region", stage_n = c(NA, 20))
  out <- predict(fit, data.frame(target_mult = c(1, 0.9)))
  again <- n_cluster(
    transform(ind, cv = cv * 0.9),
    domains = "region",
    stage_n = c(NA, 20)
  )
  expect_equal(out$.total_n, c(fit$integer$total_n, again$integer$total_n))
  expect_error(
    predict(fit, data.frame(icc_mult = 2)),
    "'icc_mult' scales icc columns.*'deff' column"
  )
})

test_that("prec_cluster() reads a deff column at given stage sizes", {
  ind <- transform(.deff_table(), cv = NULL, n_1 = 30, take_2 = 20)
  got <- prec_cluster(ind, domains = "region")$detail
  ref <- prec_multi(
    transform(ind, n_1 = NULL, take_2 = NULL, n = 600),
    domains = "region"
  )$detail
  expect_equal(got$.cv, ref$.cv, tolerance = 1e-12)
  expect_equal(got$deff, ind$deff)
})

test_that("a deff fit has no single design effect", {
  fit <- n_cluster(.deff_table(), domains = "region", stage_n = c(NA, 20))
  expect_error(design_effect(fit), "\\$indicators\\$deff")
  expect_error(effective_n(fit), "\\$indicators\\$deff")
  expect_error(
    design_effect(prec_cluster(fit)),
    "\\$params\\$indicators\\$deff"
  )
})

test_that("inputs that a design effect cannot carry are an error", {
  ind <- .deff_table()
  sn <- c(NA, 20)
  fit_with <- function(tbl = ind, ...) {
    n_cluster(tbl, domains = "region", stage_n = sn, ...)
  }
  expect_error(
    fit_with(transform(ind, icc_1 = 0.05)),
    "either a 'deff' column or the stage columns 'icc_1', not both"
  )
  expect_error(
    fit_with(transform(ind, var_ratio_1 = 2)),
    "either a 'deff' column or the stage columns 'var_ratio_1'"
  )
  pop <- "stage population sizes are not supported with a 'deff' column"
  expect_error(fit_with(N = c(500, 100)), pop)
  expect_error(fit_with(transform(ind, N_1 = 500)), pop)
  expect_error(fit_with(fpc = "stage"), pop)
  final <- "'resp_rate' must be one value for the final stage"
  expect_error(fit_with(resp_rate = c(0.9, 0.8)), final)
  expect_error(fit_with(transform(ind, resp_rate_1 = 0.9)), final)
  takes <- "'stage_n' must fix every stage after the first"
  expect_error(
    n_cluster(ind, stage_cost = c(100, 10), domains = "region"),
    takes
  )
  expect_error(
    fit_with(stage_cost = c(100, 10), budget = 1e5),
    takes
  )
  expect_error(
    n_cluster(
      ind,
      stage_cost = c(100, 10, 1),
      domains = "region",
      stage_n = c(NA, NA, 5)
    ),
    takes
  )
  for (bad in list(c(NA, 1.8, 2, 2, 2, 2), 0, -1, Inf, "2")) {
    expect_error(
      fit_with(transform(ind, deff = bad)),
      "'deff' values must be positive and finite"
    )
  }
})
