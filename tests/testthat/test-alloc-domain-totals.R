## One total per domain in n_alloc(n = c(level = total))
##
## Contract: each domain is allocated as a separate call on its strata with
## its own total. The two routes share code, so the first tests compute the
## allocation and the precision by hand (rung 1).

totals_frame <- function(...) {
  data.frame(
    province = rep(c("North", "South"), each = 2),
    stratum = rep(c("Urban", "Rural"), 2),
    N = c(2000, 3000, 1800, 3200),
    ...
  )
}

test_that("each domain total is allocated within its domain", {
  fit <- n_alloc(
    totals_frame(),
    domains = "province",
    n = c(North = 60, South = 40),
    alloc = "proportional"
  )
  expect_equal(fit$detail$.n, c(24, 36, 14.4, 25.6))
  expect_equal(fit$integer$detail$.n, c(24, 36, 14, 26))
  expect_equal(fit$domains$.n, c(60, 40))
  expect_equal(fit$integer$domains$.n, c(60, 40))
  expect_equal(fit$n, 100)
  expect_identical(fit$params$n, c(North = 60, South = 40))
  expect_true(all(is.na(fit$detail$.bound_source)))
  expect_false(any(c(".min_n", ".floor_binding") %in% names(fit$domains)))

  ## Power weights N^0.5, so the split of 60 is sqrt(2000) to sqrt(3000).
  fit <- n_alloc(
    totals_frame(),
    domains = "province",
    n = c(South = 40, North = 60),
    alloc = "power",
    alloc_q = 0.5
  )
  w <- sqrt(c(2000, 3000, 1800, 3200))
  expect_equal(
    fit$detail$.n,
    c(60 * w[1:2] / sum(w[1:2]), 40 * w[3:4] / sum(w[3:4]))
  )
  expect_identical(names(fit$params$n), c("North", "South"))
})

test_that("the precision is that of the assembled design", {
  sd <- c(12, 18, 10, 16)
  fr <- totals_frame(sd = sd, mean = 50)
  fit <- n_alloc(fr, domains = "province", n = c(North = 60, South = 40))
  w <- fr$N * sd
  expect_equal(
    fit$detail$.n,
    c(60 * w[1:2] / sum(w[1:2]), 40 * w[3:4] / sum(w[3:4]))
  )
  expect_equal(fit$integer$detail$.n, c(18, 42, 10, 30))
  for (x in list(fit, fit$integer)) {
    n_h <- x$detail$.n
    v <- (1 - n_h / fr$N) * sd^2 / n_h
    expect_equal(x$se, sqrt(sum((fr$N / sum(fr$N))^2 * v)))
    expect_equal(x$domains$.se[1L], sqrt(sum((fr$N[1:2] / 5000)^2 * v[1:2])))
  }
  ## The exact whole Neyman allocation of each domain, by enumeration.
  expect_identical(fit$integer$status, "optimal")
  v <- function(n, h) sum((fr$N[h] * sd[h])^2 / n)
  for (d in list(list(1:2, 60), list(3:4, 40))) {
    all <- vapply(1:(d[[2L]] - 1), function(k) v(c(k, d[[2L]] - k), d[[1L]]), 1)
    expect_identical(
      which.min(all),
      as.integer(fit$integer$detail$.n[d[[1L]]][1L])
    )
  }
})

## Steps of 4 and 5 units, each common to its domain. Oracle: enumeration of
## the steps of each domain (rung 2).

test_that("the integer status is judged within each domain", {
  sd <- c(12, 18, 10, 16)
  fr <- totals_frame(sd = sd, n_step = c(4, 4, 5, 5))
  fit <- n_alloc(fr, domains = "province", n = c(North = 60, South = 40))
  best <- function(h, total, step) {
    first <- seq(step, total - step, step)
    v <- vapply(
      first,
      function(k) sum((fr$N[h] * sd[h])^2 / c(k, total - k)),
      1
    )
    c(first[which.min(v)], total - first[which.min(v)])
  }
  expect_equal(fit$integer$detail$.n, c(best(1:2, 60, 4), best(3:4, 40, 5)))
  expect_identical(fit$integer$status, "optimal")
})

## At take 20 totals of 281 and 222 are 14 and 11 PSUs. As floors they
## required 300 and 240, which is more than n = 503.

test_that("a cluster domain meets its total within half a take", {
  fr <- totals_frame(N_1 = c(80, 120, 75, 130), take_2 = 20, icc_1 = 0.05)
  fit <- n_alloc(
    fr,
    domains = "province",
    n = c(North = 281, South = 222),
    alloc = "proportional"
  )
  expect_equal(fit$integer$domains$.n, c(280, 220))
  expect_equal(fit$integer$detail$.n_1, c(6, 8, 4, 7))
})

## Oracle: a separate call for each domain (rung 5, beside the tests above).

test_that("each domain equals a separate call, errors included", {
  set.seed(20261220)
  kinds <- c("element", "step", "two", "three", "free")
  solved <- failed <- character()
  for (k in 1:150) {
    kind <- kinds[(k - 1) %% 5 + 1]
    rule <- c("neyman", "optimal", "proportional", "power")[(k - 1) %% 4 + 1]
    fr <- data.frame(
      dom = c("y", "x", "y", "x", "x"),
      stratum = c("a", "a", "b", "b", "c"),
      N = sample(600:4000, 5),
      sd = sample(5:20, 5),
      mean = sample(40:60, 5)
    )
    if (kind %in% c("element", "step")) {
      fr$unit_cost <- sample(1:4, 5, TRUE)
    } else {
      fr$icc_1 <- 0.05
      fr$N_1 <- round(fr$N / 40)
    }
    if (kind == "step") {
      fr$n_step <- 4
    }
    if (kind %in% c("two", "three")) {
      fr$take_2 <- 10
    }
    if (kind == "three") {
      fr$take_3 <- 2
      fr$icc_2 <- 0.1
    }
    if (kind == "free") {
      fr$cost_1 <- 100
      fr$cost_2 <- 10
    }
    n <- c(x = sample(10:300, 1), y = sample(10:300, 1))
    if (kind == "step" && k %% 2 == 0) {
      n <- 4 * ceiling(n / 4)
    }
    run <- function(...) {
      tryCatch(
        suppressWarnings(n_alloc(..., alloc = rule, min_n_stratum = 5)),
        error = conditionMessage
      )
    }
    one <- lapply(c(y = "y", x = "x"), function(d) {
      run(fr[fr$dom == d, -1L], n = n[[d]])
    })
    all <- run(fr, domains = "dom", n = n)
    wrong <- vapply(one, is.character, NA)
    if (any(wrong)) {
      expected <- sprintf("domain '%s': %s", names(one)[wrong], one[wrong])
      expect_true(is.character(all) && all %in% expected, info = k)
      failed <- union(failed, kind)
      next
    }
    for (d in names(one)) {
      at <- fr$dom == d
      for (col in grep(
        "^\\.(n|n_1|take_2|take_3|se)$",
        names(all$detail),
        value = TRUE
      )) {
        expect_equal(
          all$detail[[col]][at],
          one[[d]]$detail[[col]],
          info = paste(k, col)
        )
        expect_equal(
          all$integer$detail[[col]][at],
          one[[d]]$integer$detail[[col]],
          info = paste(k, "integer", col)
        )
      }
    }
    expect_equal(
      all$integer$cost,
      one$x$integer$cost + one$y$integer$cost,
      info = k
    )
    solved <- union(solved, kind)
  }
  expect_setequal(solved, kinds)
  expect_true(all(c("step", "two") %in% failed))
})

test_that("the names of 'n' must be the levels of one domain column", {
  fr <- totals_frame(sd = 10, zone = c("a", "a", "b", "b"))
  run <- function(n, domains = "province", ...) {
    n_alloc(fr, domains = domains, n = n, ...)
  }
  expect_error(run(c(North = 60)), "Missing: .South.")
  expect_error(run(c(60, 40)), "named by the levels of 'province'")
  expect_error(run(c(North = 60, 40)), "named by the levels of 'province'")
  expect_error(
    run(c(North = 60, South = 40, East = 10)),
    "not in 'province': .East."
  )
  expect_error(run(c(North = 60, North = 40)), "Repeated: .North.")
  expect_error(run(c(North = 60, South = NA)), "positive and finite")
  expect_error(run(c(North = 60, South = 0)), "positive and finite")
  expect_error(
    run(c(North = 60, South = 40), domains = NULL),
    "must be one number without 'domains'"
  )
  expect_error(
    run(c(North = 60, South = 40), domains = c("province", "zone")),
    "requires a single 'domains' column"
  )
  expect_error(
    run(c(North = 60, South = 40), min_n_domain = 20),
    "'min_n_domain' applies with one overall 'n'"
  )
  expect_error(
    run(c(North = 60, South = 40), plan = svyplan(min_n_domain = 20)),
    "'min_n_domain' applies with one overall 'n'"
  )
  expect_error(
    run(c(North = 60, South = 6000)),
    "domain 'South': 'n' exceeds the maximum feasible total"
  )
  ## Another name is no level, so the value stays an overall total.
  expect_equal(run(c(total = 100))$n, 100)
  fr$province <- rep(1:2, each = 2)
  expect_equal(
    run(c("2" = 40, "1" = 60))$integer$domains$.n,
    c(60, 40)
  )
})

test_that("a refit keeps the domain totals until a new target replaces them", {
  fr <- totals_frame(sd = c(12, 18, 10, 16), mean = 50)
  fit <- n_alloc(fr, domains = "province", n = c(North = 80, South = 20))
  p <- predict(fit, data.frame(resp_rate = c(1, 0.5)))
  again <- n_alloc(
    fr,
    domains = "province",
    n = c(North = 80, South = 20),
    resp_rate = 0.5
  )
  expect_equal(p$.se, c(fit$integer$se, again$integer$se))

  single <- n_alloc(fr, domains = "province", n = 100)
  expect_equal(predict(fit, data.frame(n = 100))$.se, single$integer$se)
  back <- n_alloc(prec_alloc(fit))
  expect_equal(back$params$n, c(North = 80, South = 20))
  expect_equal(back$integer$detail$.n, fit$integer$detail$.n)
  expect_equal(
    n_alloc(prec_alloc(fit), n = 100)$integer$detail$.n,
    single$integer$detail$.n
  )
  expect_equal(n_alloc(prec_alloc(single))$params$n, 100)
})

test_that("the summary states the fixed domain samples", {
  fit <- n_alloc(
    totals_frame(),
    domains = "province",
    n = c(North = 60, South = 40),
    alloc = "power"
  )
  expect_identical(
    summary(fit)$question,
    "distribute fixed domain samples (100 in total) using power allocation"
  )
  lines <- capture.output(print(fit))
  expect_length(grep("min_n_domain|active", lines), 0L)
  expect_length(grep("^North +60$", lines), 1L)
  expect_length(grep("^South +40$", lines), 1L)
})

test_that("a warning of one domain names the domain", {
  fr <- totals_frame(N_1 = c(80, 120, 75, 130), take_2 = 20, icc_1 = 0.05)
  expect_warning(
    n_alloc(
      fr,
      domains = "province",
      n = c(North = 280, South = 40),
      alloc = "proportional"
    ),
    "^domain 'South': strata 'Urban', 'Rural' each have a single PSU",
    class = "svyplan_warning_lonely_psu"
  )
})
