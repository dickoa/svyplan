## The cv mode with domains, each domain at its own minimum

ten_regions <- function() {
  set.seed(4)
  R <- 10
  fr <- data.frame(
    region = rep(sprintf("R%02d", 1:R), each = 2),
    area = rep(c("urban", "rural"), R)
  )
  fr$stratum <- paste(fr$region, fr$area)
  fr$N <- round(
    rep(exp(seq(log(4e5), log(2e4), length.out = R)), each = 2) *
      rep(c(0.4, 0.6), R)
  )
  fr$p <- round(runif(2 * R, 0.15, 0.6), 2)
  fr
}

per_domain <- function(fr, dom, ...) {
  parts <- lapply(split(fr, fr[[dom]]), function(f) n_alloc(f, ...))
  list(
    n = sum(vapply(parts, function(x) x$continuous$n, numeric(1))),
    n_int = sum(vapply(parts, function(x) sum(x$detail$.n), numeric(1)))
  )
}

## C1. The continuous design

test_that("each domain sits at its own smallest total", {
  fr <- ten_regions()
  for (rule in c("neyman", "proportional", "power")) {
    fit <- n_alloc(fr, domains = "region", cv = 0.05, alloc = rule)
    expect_equal(
      fit$continuous$n,
      per_domain(fr, "region", cv = 0.05, alloc = rule)$n,
      info = rule
    )
    expect_equal(
      fit$continuous$domains$.cv,
      rep(0.05, 10),
      tolerance = 1e-6,
      info = rule
    )
  }
})

test_that("the domain minimum is the joint mode's minimum", {
  fr <- ten_regions()
  fit <- n_alloc(fr, domains = "region", cv = 0.05)
  joint <- n_alloc_joint(
    fr[, c("stratum", "region", "N")],
    measures = data.frame(stratum = fr$stratum, name = "y", p = fr$p),
    targets = data.frame(name = "y", domain = "region", cv = 0.05)
  )
  expect_equal(fit$continuous$n, joint$continuous$n, tolerance = 1e-6)
  expect_equal(sum(fit$detail$.n), sum(joint$detail$.n))
})

test_that("the documented example needs 104 units", {
  fd <- data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = c(55, 48, 58, 50)
  )
  fit <- n_alloc(
    fd,
    domains = "province",
    cv = 0.04,
    alloc = "power",
    alloc_q = 0.3
  )
  expect_identical(sum(fit$detail$.n), 104L)
})

test_that("a floor raises only the domains the target leaves below it", {
  fr <- data.frame(
    stratum = paste(rep(c("A", "B", "C"), each = 2), c("u", "r")),
    province = rep(c("A", "B", "C"), each = 2),
    N = c(20000, 30000, 8000, 12000, 3000, 4000),
    p = c(0.2, 0.35, 0.25, 0.4, 0.3, 0.45)
  )
  free <- n_alloc(fr, domains = "province", cv = 0.09)
  held <- n_alloc(fr, domains = "province", cv = 0.09, min_n_domain = 250)
  low <- free$continuous$domains$.n < 250
  expect_equal(held$continuous$domains$.n[low], rep(250, sum(low)))
  expect_equal(
    held$continuous$domains$.n[!low],
    free$continuous$domains$.n[!low]
  )
  expect_identical(held$continuous$domains$.floor_binding, low)
})

test_that("a domain that cannot reach the target is named", {
  # A census always reaches a target, so the cap here is the PSU universe.
  fr <- data.frame(
    stratum = c("a", "b", "c"),
    region = c("N", "N", "S"),
    N = c(3000, 5000, 2000),
    N_1 = c(100, 100, 3),
    p = c(0.2, 0.4, 0.3),
    icc_1 = 0.1,
    take_2 = 10,
    cost_1 = 300,
    cost_2 = 20
  )
  expect_error(
    suppressWarnings(n_alloc(fr, domains = "region", cv = 0.05)),
    "unattainable in domain"
  )
})

test_that("a cluster frame takes each domain's minimum", {
  fr <- data.frame(
    stratum = paste(rep(c("A", "B", "C"), each = 2), c("u", "r")),
    province = rep(c("A", "B", "C"), each = 2),
    N = c(20000, 30000, 8000, 12000, 3000, 4000),
    N_1 = c(200, 300, 80, 120, 30, 40),
    p = c(0.2, 0.35, 0.25, 0.4, 0.3, 0.45),
    icc_1 = 0.05,
    take_2 = 12,
    cost_1 = 300,
    cost_2 = 20
  )
  fit <- suppressWarnings(n_alloc(fr, domains = "province", cv = 0.09))
  own <- vapply(
    split(fr, fr$province),
    function(f) {
      suppressWarnings(n_alloc(f, cv = 0.09))$continuous$n
    },
    numeric(1)
  )
  expect_equal(fit$continuous$domains$.n, unname(own))
  expect_true(all(
    as.numeric(tapply(fit$detail$.n, fr$province, sum)) >= unname(own) - 1e-9
  ))
})

## C2. The whole design

test_that("each domain's whole design is its cheapest", {
  fr <- data.frame(
    stratum = c("a", "b", "c", "d"),
    region = c("N", "N", "S", "S"),
    N = c(400, 600, 300, 500),
    sd = c(4, 9, 6, 2),
    mean = c(20, 25, 30, 22),
    unit_cost = c(1, 2, 1, 3)
  )
  fit <- n_alloc(fr, domains = "region", cv = 0.03, alloc = "optimal")
  # Exhaustive: the cheapest whole pair in each domain meeting its cv.
  for (r in c("N", "S")) {
    idx <- which(fr$region == r)
    W <- fr$N[idx] / sum(fr$N[idx])
    ybar <- sum(W * fr$mean[idx])
    best <- Inf
    for (a in 1:120) {
      for (b in 1:120) {
        n <- c(a, b)
        v <- sum(W^2 * fr$sd[idx]^2 * (1 / n - 1 / fr$N[idx]))
        if (sqrt(v) / ybar <= 0.03 + 1e-12) {
          best <- min(best, sum(fr$unit_cost[idx] * n))
        }
      }
    }
    expect_equal(
      sum(fr$unit_cost[idx] * fit$detail$.n[idx]),
      best,
      info = r
    )
  }
})

test_that("a domain its stratum minimums already satisfy stays at them", {
  fr <- data.frame(
    stratum = c("a", "b", "c", "d"),
    region = c("N", "N", "S", "S"),
    N = c(4000, 6000, 3000, 5000),
    p = c(0.5, 0.5, 0.5, 0.5),
    min_n_stratum = c(1, 1, 200, 200)
  )
  fit <- n_alloc(fr, domains = "region", cv = 0.08)
  expect_equal(fit$continuous$domains$.n[2L], 400)
  expect_lt(fit$continuous$domains$.cv[2L], 0.08)
  expect_equal(fit$continuous$domains$.cv[1L], 0.08, tolerance = 1e-6)
})

## C3. The whole-cluster design per domain

cluster_regions <- function(free_take = FALSE) {
  set.seed(11)
  R <- 3
  fr <- data.frame(
    region = rep(sprintf("R%02d", 1:R), each = 2),
    area = rep(c("urban", "rural"), R)
  )
  fr$stratum <- paste(fr$region, fr$area)
  fr$N <- round(rep(c(1e5, 5e4, 2e4), each = 2) * rep(c(0.4, 0.6), R))
  fr$N_1 <- round(fr$N / 120)
  fr$p <- round(runif(2 * R, 0.15, 0.6), 2)
  fr$icc_1 <- round(runif(2 * R, 0.02, 0.15), 3)
  if (!free_take) {
    fr$take_2 <- 15
  }
  fr$cost_1 <- round(runif(2 * R, 200, 600))
  fr$cost_2 <- round(runif(2 * R, 10, 30))
  fr
}

expect_domains_searched <- function(fr, cv, alloc) {
  fit <- suppressWarnings(n_alloc(
    fr,
    domains = "region",
    cv = cv,
    alloc = alloc
  ))
  for (r in unique(fr$region)) {
    idx <- which(fr$region == r)
    own <- suppressWarnings(n_alloc(fr[idx, ], cv = cv, alloc = alloc))
    expect_identical(
      fit$detail$.n_1[idx],
      own$detail$.n_1,
      info = paste(alloc, r)
    )
    expect_identical(
      fit$detail$.take_2[idx],
      own$detail$.take_2,
      info = paste(alloc, r)
    )
  }
  expect_named(fit$optimization$domains, names(fit$params$domain_idx))
  fit
}

test_that("each domain's whole cluster design is the one it gets alone", {
  for (alloc in c("neyman", "optimal")) {
    expect_domains_searched(cluster_regions(), 0.08, alloc)
  }
  # A free take under "optimal" may rise past N_1 * take_2, as the
  # national search lets it.
  expect_domains_searched(cluster_regions(free_take = TRUE), 0.06, "optimal")
})

test_that("a free take rises past N_1 * take_2 in a domain search", {
  fr <- cluster_regions(free_take = TRUE)
  fr$N_1 <- c(12, 15, 8, 10, 5, 6)
  fit <- expect_domains_searched(fr, 0.05, "optimal")
  # The PSU universe binds, so the take rises above the rule's take.
  expect_true(any(fit$detail$.n_1 == fr$N_1))
})

test_that("a domain mixing fixed and free takes is searched as one", {
  fr <- cluster_regions(free_take = TRUE)
  fr$take_2 <- c(15, NA, NA, 20, NA, NA)
  expect_domains_searched(fr, 0.06, "optimal")
})

test_that("a floor still holds the cluster domains it binds", {
  fr <- cluster_regions()
  free <- suppressWarnings(n_alloc(fr, domains = "region", cv = 0.08))
  held <- suppressWarnings(n_alloc(
    fr,
    domains = "region",
    cv = 0.08,
    min_n_domain = 700
  ))
  totals <- as.numeric(tapply(held$detail$.n, fr$region, sum))
  expect_true(all(totals >= 700))
  low <- free$continuous$domains$.n < 700
  expect_identical(held$continuous$domains$.floor_binding, low)
  # A domain the floor leaves alone keeps its searched design.
  keep <- which(fr$region %in% unique(fr$region)[!low])
  expect_identical(
    held$detail$.n_1[keep],
    free$detail$.n_1[keep]
  )
  # A held domain keeps the rule's shares at the floor, each stratum within
  # one PSU of its continuous size.
  floored <- which(fr$region %in% unique(fr$region)[low])
  d <- held$detail[floored, ]
  expect_gt(length(floored), 0L)
  expect_true(all(
    abs(d$.n_1 * d$.take_2 - held$continuous$detail$.n[floored]) <=
      d$.take_2 + 1e-9
  ))
})

## C3. Domains tied at the worst cv

# D1 and D2 tie at the worst cv, so a PSU in either leaves it unchanged.
tied_domains <- function(stages) {
  fr <- data.frame(
    stratum = c("D0", "D1", "D2"),
    dom = c("D0", "D1", "D2"),
    N = 1000,
    N_1 = 50,
    sd = c(8, 20, 20),
    mean = 50,
    icc_1 = 0.05,
    cost_1 = 100,
    cost_2 = 10
  )
  if (stages == 3L) {
    fr$N <- 4000
    fr$N_2 <- 400
    fr$icc_2 <- 0.1
    fr$cost_2 <- 20
    fr$cost_3 <- 10
    fr$take_3 <- 5
  }
  fr
}

test_that("a domain that passes takes no PSU from a tie elsewhere", {
  cases <- expand.grid(
    stages = 2:3,
    fpc = c("unit", "stage", "none"),
    alloc = c("proportional", "power"),
    stringsAsFactors = FALSE
  )
  cv <- c(`2` = 0.04, `3` = 0.06)
  seen <- character()
  for (i in seq_len(nrow(cases))) {
    k <- cases[i, ]
    fr <- tied_domains(k$stages)
    goal <- cv[[as.character(k$stages)]]
    fit_at <- function(f) {
      suppressWarnings(n_alloc(
        f,
        domains = "dom",
        cv = goal,
        alloc = k$alloc,
        fpc = k$fpc
      ))
    }
    own <- vapply(
      seq_len(nrow(fr)),
      function(h) {
        fit_at(fr[h, ])$detail$.n_1
      },
      numeric(1)
    )
    for (ord in list(1:3, c(2, 1, 3), c(3, 2, 1))) {
      fit <- fit_at(fr[ord, ])
      got <- setNames(fit$detail$.n_1, fr$stratum[ord])[fr$stratum]
      expect_equal(unname(got), own, info = paste(k, collapse = " "))
      expect_true(all(fit$continuous$domains$.cv <= goal + 1e-8))
      seen <- c(seen, paste(c(k, ord), collapse = "/"))
    }
    expect_identical(own[2], own[3])
    expect_lt(own[1], fr$N_1[1])
  }
  expect_length(unique(seen), 3L * nrow(cases))
})
