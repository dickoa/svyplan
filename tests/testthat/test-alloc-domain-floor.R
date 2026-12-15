## Floors on domain totals in the classic modes

floor_frame <- function() {
  data.frame(
    stratum = paste(rep(c("A", "B", "C"), each = 2), c("u", "r")),
    province = rep(c("A", "B", "C"), each = 2),
    N = c(20000, 30000, 8000, 12000, 3000, 4000),
    p = c(0.2, 0.35, 0.25, 0.4, 0.3, 0.45)
  )
}

domain_totals <- function(fit, solution = "continuous") {
  d <- if (solution == "integer") fit$integer$detail else fit$detail
  as.numeric(tapply(d$.n, d$province, sum))
}

## D1. The floored allocation

test_that("held domains keep the rule inside, free domains a common scale", {
  a_h <- c(4, 6, 1, 2, 0.5, 0.8)
  dom <- c(1, 1, 2, 2, 3, 3)
  m_h <- rep(1, 6)
  M_h <- rep(1e4, 6)
  floor_d <- c(0, 300, 300)
  n_h <- svyplan:::.rna_alloc_floored(a_h, 1500, m_h, M_h, dom, floor_d)
  expect_equal(sum(n_h), 1500)
  totals <- tapply(n_h, dom, sum)
  expect_equal(as.numeric(totals[2:3]), c(300, 300))
  ratio <- n_h / a_h
  expect_equal(ratio[1], ratio[2])
  expect_equal(ratio[3], ratio[4])
  expect_equal(ratio[5], ratio[6])
  # A held domain gets more per unit of a_h than the free scale gives.
  expect_gt(ratio[3], ratio[1])
  expect_gt(ratio[5], ratio[1])
  # No feasible move between the free domain's strata and a held domain
  # lowers sum(a_h^2 / n_h).
  obj <- function(n) sum(a_h^2 / n)
  shift <- n_h
  shift[1] <- shift[1] + 1
  shift[2] <- shift[2] - 1
  expect_gte(obj(shift), obj(n_h))
  shift <- n_h
  shift[3] <- shift[3] + 1
  shift[1] <- shift[1] - 1
  expect_gte(obj(shift), obj(n_h))
  # Without floors it is the plain bounded allocation.
  expect_equal(
    svyplan:::.rna_alloc_floored(a_h, 1500, m_h, M_h, dom, rep(0, 3)),
    svyplan:::.rna_alloc(a_h, 1500, m_h, M_h)
  )
})

## D2. Through n_alloc()

test_that("a floor that does not bind changes nothing", {
  fr <- floor_frame()
  base <- n_alloc(fr, n = 1500, domains = "province")
  slack <- n_alloc(fr, n = 1500, domains = "province", min_n_domain = 100)
  expect_equal(slack$detail$.n, base$detail$.n)
  expect_equal(slack$integer$detail$.n, base$integer$detail$.n)
  expect_false(any(slack$domains$.floor_binding))
})

test_that("binding floors hold in the design and in whole units", {
  fr <- floor_frame()
  fit <- n_alloc(fr, n = 1500, domains = "province", min_n_domain = 400)
  expect_equal(domain_totals(fit), c(700, 400, 400))
  expect_true(all(domain_totals(fit, "integer") >= 400))
  expect_identical(sum(fit$integer$detail$.n), 1500L)
  expect_identical(fit$domains$.floor_binding, c(FALSE, TRUE, TRUE))
  expect_identical(fit$detail$.bound_source[3:6], rep("min_n_domain", 4))
  expect_equal(fit$params$min_n_domain, 400)

  tab <- data.frame(domain = "province", level = "C", min_n = 500)
  fit <- n_alloc(fr, n = 1500, domains = "province", min_n_domain = tab)
  expect_equal(domain_totals(fit)[3], 500)
  expect_equal(fit$domains$.min_n, c(NA, NA, 500))
})

test_that("floors in cv and budget modes keep the targets", {
  fr <- floor_frame()
  fit <- n_alloc(fr, cv = 0.09, domains = "province", min_n_domain = 400)
  expect_true(all(fit$domains$.cv <= 0.09 + 1e-8))
  expect_true(all(domain_totals(fit, "integer") >= 400))
  # The floors alone meet the target, so the smallest design is the floors.
  expect_equal(sum(fit$detail$.n), 1200)
  # Here they do not, and the worst domain sits on the target.
  fit <- n_alloc(fr, cv = 0.07, domains = "province", min_n_domain = 400)
  expect_equal(max(fit$domains$.cv), 0.07, tolerance = 1e-6)
  expect_true(all(domain_totals(fit) >= 400 - 1e-8))

  fr$unit_cost <- c(10, 20, 10, 20, 15, 30)
  fit <- n_alloc(
    fr,
    budget = 30000,
    domains = "province",
    min_n_domain = 300,
    alloc = "optimal"
  )
  expect_true(all(domain_totals(fit, "integer") >= 300))
  expect_lte(sum(fit$integer$detail$.n * fr$unit_cost), 30000)
})

test_that("a cluster frame keeps the floors in whole PSUs", {
  fr <- transform(
    floor_frame(),
    N_1 = c(200, 300, 80, 120, 30, 40),
    icc_1 = 0.05,
    take_2 = 12,
    cost_1 = 300,
    cost_2 = 20
  )
  for (mode in list(list(n = 1500), list(cv = 0.09), list(budget = 60000))) {
    fit <- suppressWarnings(do.call(
      n_alloc,
      c(list(fr, domains = "province", min_n_domain = 400), mode)
    ))
    expect_true(all(domain_totals(fit, "integer") >= 400), info = names(mode))
    if (!is.null(mode$budget)) {
      expect_lte(fit$integer$cost, 60000)
    }
  }
})

test_that("predict() and a summary keep the floors", {
  fr <- floor_frame()
  fit <- n_alloc(fr, n = 1500, domains = "province", min_n_domain = 400)
  res <- predict(fit, data.frame(n = 1500))
  expect_equal(res$.cv, fit$integer$cv)
  expect_no_error(capture.output(print(fit), summary(fit)))
})

test_that("floors are an error where they cannot apply", {
  fr <- floor_frame()
  expect_error(
    n_alloc(fr, n = 1000, domains = "province", min_n_domain = 400),
    "below the 1200 the domain floors require"
  )
  expect_error(n_alloc(fr, n = 1500, min_n_domain = 400), "requires 'domains'")
  expect_error(
    n_alloc(
      transform(fr, zone = "z"),
      n = 1500,
      domains = c("province", "zone"),
      min_n_domain = 400
    ),
    "one 'domains' column"
  )
  expect_error(
    n_alloc(fr, n = 1500, domains = "province", min_n_domain = 10000),
    "exceeds what domain"
  )
  expect_error(
    n_alloc(
      fr,
      n = 1500,
      domains = "province",
      min_n_domain = data.frame(domain = "province", level = "Z", min_n = 10)
    ),
    "not in 'province'"
  )
  expect_error(
    n_alloc(fr, n = 1500, domains = "province", min_n_domain = -1),
    "non-negative"
  )
  expect_warning(
    n_alloc(fr, n = 1500, domains = "province", min_n_domain = 1),
    "changes nothing"
  )
  measures <- data.frame(stratum = fr$stratum, name = "y", p = fr$p)
  targets <- data.frame(name = "y", cv = 0.05)
  expect_error(
    n_alloc_joint(
      fr,
      measures = measures,
      targets = targets,
      domains = "province",
      min_n_domain = 400
    ),
    "belongs? to n_alloc\\(\\)"
  )
})

test_that("floors survive the round trip through prec_alloc()", {
  fr <- floor_frame()
  fit <- n_alloc(fr, n = 1500, domains = "province", min_n_domain = 400)
  fixed <- prec_alloc(fit)
  expect_equal(fixed$params$min_n_domain, 400)
  back <- n_alloc(fixed, n = 1500)
  expect_equal(domain_totals(back), domain_totals(fit))
  back <- n_alloc(fixed, cv = 0.09)
  expect_true(all(domain_totals(back) >= 400 - 1e-8))
  expect_equal(back$params$min_n_domain, 400)
  # A precision result built from sizes carries no floors.
  expect_null(
    prec_alloc(
      fr,
      n = fit$integer$detail$.n,
      domains = "province"
    )$params$min_n_domain
  )
})

test_that("the floor repair keeps every stratum on its n_step", {
  frame <- data.frame(
    stratum = c("a", "b"),
    region = c("A", "B"),
    N = c(2000, 200),
    p = 0.3,
    n_step = 12
  )
  fit <- n_alloc(frame, n = 72, domains = "region", min_n_domain = 25)
  expect_equal(fit$integer$detail$.n, c(36, 36))

  # unequal steps in each mode
  frame <- data.frame(
    stratum = letters[1:4],
    region = rep(c("A", "B"), each = 2),
    N = c(2000, 400, 150, 2000),
    p = c(0.2, 0.4, 0.3, 0.1),
    unit_cost = c(1, 3, 2, 4),
    n_step = c(4, 6, 12, 1)
  )
  for (args in list(list(n = 240), list(cv = 0.08), list(budget = 900))) {
    fit <- suppressWarnings(do.call(
      n_alloc,
      c(list(frame, domains = "region", min_n_domain = 80), args)
    ))
    n_int <- fit$integer$detail$.n
    expect_true(all(n_int %% frame$n_step == 0))
    expect_true(all(tapply(n_int, frame$region, sum) >= 80))
    expect_true(all(n_int <= frame$N))
    if (!is.null(args$n)) {
      expect_equal(sum(n_int), 240)
    }
    if (!is.null(args$budget)) expect_lte(sum(n_int * frame$unit_cost), 900)
  }
})

test_that("a total the floored steps reach only by moving strata together", {
  # domain B moves in steps of 6, so its floor of 40 costs 42, and A must
  # give back 2 with steps of 4 and 6: one more step of 4, one fewer of 6
  frame <- data.frame(
    stratum = letters[1:4],
    region = rep(c("A", "B"), each = 2),
    N = c(2000, 2000, 150, 150),
    p = c(0.2221891, 0.2567148, 0.1899314, 0.3787320),
    unit_cost = c(4, 3, 3, 2),
    n_step = c(4, 6, 6, 6)
  )
  fit <- suppressWarnings(
    n_alloc(frame, n = 276, domains = "region", min_n_domain = 40)
  )
  n_int <- fit$integer$detail$.n
  expect_equal(sum(n_int), 276)
  expect_true(all(n_int %% frame$n_step == 0))
  expect_true(all(tapply(n_int, frame$region, sum) >= 40))
  expect_true(all(abs(n_int - fit$detail$.n) <= 2 * frame$n_step))
})

## The status of a design searched by domain

floor_status <- function(fit) {
  vapply(
    fit$optimization$domains,
    function(r) {
      paste(c(r$status, r$reason), collapse = ":")
    },
    character(1)
  )
}

test_that("a domain its floor sets is not reported as searched", {
  routes <- character(0)
  fd <- data.frame(
    stratum = c("A", "B"),
    reg = c("X", "Y"),
    N = 10000,
    mean = 50,
    sd = 10,
    icc_1 = .05,
    icc_2 = .1,
    cost_1 = 500,
    cost_2 = 100,
    cost_3 = 20
  )
  fd2 <- fd[, setdiff(names(fd), c("icc_2", "cost_3"))]
  fd2$cost_2 <- 20
  fe <- data.frame(
    stratum = c("A", "B"),
    reg = c("X", "Y"),
    N = 10000,
    mean = 50,
    sd = 10
  )
  for (route in c("three-stage", "two-stage", "element")) {
    frame <- switch(route, `three-stage` = fd, `two-stage` = fd2, element = fe)
    fit <- suppressWarnings(n_alloc(
      frame,
      cv = .1,
      min_n_domain = 500,
      domains = "reg",
      alloc = "optimal"
    ))
    expect_identical(fit$integer$status, "heuristic", info = route)
    expect_identical(
      unname(floor_status(fit)),
      c("heuristic:floor", "heuristic:floor"),
      info = route
    )
    expect_output(print(fit), "search +not run", info = route)
    routes <- c(routes, route)
  }
  expect_setequal(routes, c("three-stage", "two-stage", "element"))
})

test_that("a searched domain keeps its proof with a floored one", {
  fm <- data.frame(
    stratum = c("A", "B"),
    reg = c("X", "Y"),
    N = 10000,
    mean = 50,
    sd = c(10, 60),
    icc_1 = .05,
    icc_2 = .1,
    cost_1 = 500,
    cost_2 = 100,
    cost_3 = 20
  )
  fit <- suppressWarnings(n_alloc(
    fm,
    cv = .1,
    min_n_domain = 300,
    domains = "reg",
    alloc = "optimal"
  ))
  expect_identical(fit$integer$status, "heuristic")
  expect_identical(unname(floor_status(fit)), c("heuristic:floor", "optimal"))
})

## A searched domain the floor repair changes

test_that("a floor repair after the search is reported as such", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    region = c("N", "N", "S"),
    N = 200,
    mean = 10,
    sd = c(2, 9.02, 2),
    unit_cost = c(4, 1, 1)
  )
  args <- list(
    fr,
    cv = 0.114105214604767,
    alloc = "optimal",
    domains = "region",
    fpc = "none"
  )
  free <- do.call(n_alloc, args)
  floored <- do.call(
    n_alloc,
    c(
      args,
      list(
        min_n_domain = data.frame(domain = "region", level = "N", min_n = 25)
      )
    )
  )
  in_n <- fr$region == "N"
  expect_equal(sum(free$integer$detail$.n[in_n]), 24)
  expect_equal(sum(floored$integer$detail$.n[in_n]), 25)
  expect_equal(sum(floored$detail$.n[in_n]), 25.05, tolerance = 1e-9)
  rec <- floored$optimization$domains
  expect_identical(rec[["1_N"]]$status, "heuristic")
  expect_identical(rec[["1_N"]]$reason, "floor repair")
  expect_identical(rec[["1_N"]]$search$status, "optimal")
  expect_identical(rec[["1_S"]]$status, "optimal")
  for (out in list(
    capture.output(print(floored)),
    capture.output(print(summary(floored)))
  )) {
    txt <- paste(trimws(out), collapse = " ")
    expect_match(txt, "search +ran, then the floor repair raised")
    expect_no_match(txt, "search +not run")
  }
})

## Domain floors under a budget with unequal unit costs

## The floor repair trimmed by fractional part alone, so with unit cost 100
## in one stratum and 10 elsewhere it refused a budget of 1485 that 118,280
## whole designs meet, the cheapest at 620. Oracle (rung 2): the domains are
## independent in cost, so enumerating the whole sizes of each domain's two
## strata gives the cheapest design that meets every floor. The repair may
## refuse only when that design is over the budget. The budgets sit just
## above the least one the continuous stage accepts, where rounding needs
## the repair.
test_that("domain floors under a budget are an error only when no design fits", {
  skip_on_cran()
  fit_at <- function(fr, md, budget) {
    tryCatch(
      n_alloc(
        fr,
        domains = "dom",
        budget = budget,
        min_n_domain = md,
        alloc = "neyman",
        min_n_stratum = 2
      ),
      error = function(e) conditionMessage(e)
    )
  }
  cheapest_of <- function(fr, need) {
    total <- 0
    for (d in 1:2) {
      h <- 2 * d - c(1, 0)
      g <- expand.grid(a = 2:80, b = 2:80)
      g <- g[g$a + g$b >= need[d], ]
      total <- total + min(fr$unit_cost[h[1]] * g$a + fr$unit_cost[h[2]] * g$b)
    }
    total
  }
  repair <- "no whole design meets every 'min_n_domain' floor"
  check <- function(fr, need, budget) {
    md <- data.frame(domain = "dom", level = c("D1", "D2"), min_n = need)
    fit <- fit_at(fr, md, budget)
    info <- paste(round(budget, 4), paste(need, collapse = "/"))
    if (is.character(fit)) {
      if (grepl(repair, fit, fixed = TRUE)) {
        expect_gt(cheapest_of(fr, need), budget)
      }
      return(0L)
    }
    n <- fit$integer$detail$.n
    expect_lte(sum(fr$unit_cost * n), budget * (1 + 1e-9))
    expect_true(all(c(sum(n[1:2]), sum(n[3:4])) >= need), info = info)
    1L
  }
  fr <- data.frame(
    dom = c("D1", "D1", "D2", "D2"),
    stratum = c("A", "B", "C", "D"),
    N = c(1060, 1040, 1000, 1000),
    sd = c(10, 10, 100, 100),
    unit_cost = c(100, 10, 10, 10)
  )
  fitted <- 0L
  for (budget in seq(1300, 1700, by = 5)) {
    fitted <- fitted + check(fr, c(21, 32), budget)
  }
  expect_identical(check(fr, c(21, 32), 1485), 1L)

  set.seed(31)
  for (i in seq_len(20)) {
    fr$N <- sample(800:1200, 4)
    fr$unit_cost <- sample(c(100, 10, 10, 10))
    fr$sd <- sample(c(10, 10, 100, 100))
    need <- sample(15:40, 2)
    md <- data.frame(domain = "dom", level = c("D1", "D2"), min_n = need)
    lo <- 100
    hi <- 20000
    for (k in seq_len(30)) {
      mid <- (lo + hi) / 2
      r <- fit_at(fr, md, mid)
      if (is.character(r) && !grepl(repair, r, fixed = TRUE)) {
        lo <- mid
      } else {
        hi <- mid
      }
    }
    for (u in c(0, 0.01, 0.03, 0.1)) {
      fitted <- fitted + check(fr, need, hi * (1 + u))
    }
  }
  expect_gt(fitted, 100L)
})

## Cluster domain floors past n

## Floors that the whole clusters meet only by fielding more than n plus
## half a take were returned without a message: floors of 46 and 46 at a
## take of 15 fielded 120 units for n = 100. The total is now checked after
## the floors are restored. Oracle (rung 1): each domain needs 4 PSUs of 15
## units to reach 46, so 120 units, while floors of 60 and 30 fit in 105.
test_that("cluster floors that push the total past n are an error", {
  fr <- data.frame(
    dom = c("D1", "D1", "D2", "D2"),
    stratum = c("A", "B", "C", "D"),
    N = 1000,
    N_1 = 50,
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    take_2 = 15
  )
  fit_floors <- function(fl) {
    md <- data.frame(domain = "dom", level = c("D1", "D2"), min_n = fl)
    suppressWarnings(n_alloc(fr, n = 100, domains = "dom", min_n_domain = md))
  }
  expect_error(
    fit_floors(c(46, 46)),
    "meets the 'min_n_domain' floors holds 120 units, more than n = 100"
  )
  fit <- fit_floors(c(60, 30))
  expect_equal(fit$integer$n, 105)
  n <- fit$integer$detail$.n_1 * 15
  expect_true(sum(n[1:2]) >= 60 && sum(n[3:4]) >= 30)
})
